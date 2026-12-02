! Last update: 28/10/2025

! For moloch.

! Subroutine setup_ecrad (to be called by moloch only at the beginning of each run) defines the
! ecrad configuration, calling setup_radiation_scheme of ecrad.
! Subroutine radintecrad is the interface to radiation_scheme of ecrad 1.5 (IFS radiation scheme,
! branch ifs-environment).

! The "astronomical functions" that define the solar input are computed in subroutine astronomy.

! Method 2: aerosol and gases are read from netcdf files and interpolated and defined on reduced matrices
! (alternate points, where ecrad is applied) in order to save memory - not very useful for checking and
! plotting. For this, the version with full matrices is more suitable.

! Subroutines read_aerosol_cams and aerosol_gas_def read the CAMS aerosol climatology (11 types)
! from a netcdf file and interpolate the aerosols on the model grid.
! Similarly, subroutines read_greenh_gases and gas_def read and interpolate the climatology of
! 8 greenhouse gases (nitrogen dioxide is assumed uniform and constant in time).
! Average global concentrations have been updated for 2022-23.
! Additional subroutines are used to read netcdf files and for the vertical and horizontal interpolations
! to the model grid. Subroutine plotout (only for verification plots) is included in moloch.
! The netcdf fortran libraries ("libnetcdff" for gfortran and/or ifort compilers) must be available.
!##################################################################################################################
module ecrad_setup

! Module saving and passing the object yradiation, defined by setup_ecrad, to radintecrad.
! yradiation: object to be defined by the setup_radiation_scheme routine (in the radiation_setup.F90 module).
! type(tradiation): tradiation is defined in radiation_setup.F90.

use radiation_setup, only : tradiation
type(tradiation) :: yradiation
end module ecrad_setup
!##################################################################################################################
module mod_aerosol

! Module for aerosol types, defined by aerosol_cams_def.

use mod_moloch, only : nlon, nlat, nlev, nlonr

integer, parameter :: nlon_rd = nlonr, nlat_rd = nlat/2 - 1, ntot_rd = nlon_rd*nlat_rd
integer, parameter :: nlon_aer = 120, nlat_aer = 61, nlev_aer = 60, naer = 11, nlon_aerp1 = nlon_aer + 1

real, dimension(nlon_aerp1) :: lon_aer
real, dimension(nlat_aer) :: lat_aer
real, dimension(nlon_aerp1, nlat_aer, nlev_aer) :: p_aer
real, dimension(nlon_aerp1, nlat_aer, nlev_aer) :: p_delta_aer
real, dimension(nlon_aerp1, nlat_aer, nlev_aer, naer) :: aeros_matrix
real, dimension(nlon_aerp1, nlat_aer, nlev_aer) :: aerotot_matrix
real, dimension(nlon, nlat, nlev_aer) :: p_aer_mod_gr
real, dimension(nlon_rd, nlat_rd, nlev_aer) :: p_aer_mod_gr_rd
real, dimension(nlon_rd, nlat_rd, nlev, naer) :: aerosol_cams_rd

! no netcdf --->
integer, parameter :: ntime = 12
real, dimension(nlon_aer, nlat_aer, nlev_aer, ntime) :: hlev_pressure, hlev_pressure_delta, &
  aerosol01_rd, aerosol02_rd, aerosol03_rd, aerosol04_rd, aerosol05_rd, &
  aerosol06_rd, aerosol07_rd, aerosol08_rd, aerosol09_rd, aerosol10_rd, &
  aerosol11_rd
! <---

end module mod_aerosol
!##################################################################################################################
module mod_gases

! Module for greenhouse gases, defined by read_greenh_gases.

use mod_moloch, only : nlon, nlat, nlev, nlonr
use mod_aerosol, only: nlon_rd, nlat_rd, ntot_rd

integer, parameter :: nlon_gas = 2, nlat_gas = 64, nlev_gas = 91, ngas = 8, nlat_gasp2 = nlat_gas + 2

real, dimension(nlon_gas) :: lon_gas
real, dimension(nlat_gasp2) :: lat_gas
real, dimension(nlon_gas, nlat_gasp2, nlev_gas) :: p_gas
real, dimension(nlon_gas, nlat_gasp2, nlev_gas, ngas) :: gas_matrix
real, dimension(nlon_rd, nlat_rd, nlev_gas) :: p_gas_mod_gr_rd
real, dimension(nlon_rd, nlat_rd, nlev, ngas) :: gases_rd

! no netcdf --->
integer, parameter :: ntime = 12
real, dimension(nlat_gas) :: lat_gas_rd
real, dimension(nlev_gas) :: p_gas_rd
real, dimension(nlat_gas,nlev_gas,ntime) :: gas1_rd, gas2_rd, gas3_rd, gas4_rd, gas5_rd, gas6_rd, gas7_rd, gas8_rd
! <---

end module mod_gases
!##################################################################################################################
subroutine setup_ecrad

! Interface to the definition of ecrad radiation configuration.
! Calls subroutine setup_radiation_scheme of ecrad.

! Setup_radiation_scheme is a subroutine in module ifs/radiation_setup.F90.
! It must be called only once, at the 1st model step.

use parkind1,        only : jprb, jpim             ! defines precision
use radiation_setup, only : setup_radiation_scheme ! is a subroutine
use ecrad_setup
use mod_moloch, only : myid

implicit none

logical :: ldoutput

if (myid.eq.0) then
ldoutput = .true.  ! if true prints all configuration details, if false prints less info
else
ldoutput = .false.
endif
ldoutput = .false. ! no printout (commented printouts in: yoe_spectral_planck.F90,
!                    radiation_aerosol_optics_data.F90, rrtm_kgb1.F90, srtm_kgb16.F90)

call setup_radiation_scheme(yradiation, ldoutput)
if (myid.eq.0) then
print*, "Ecrad setup completed"
endif

end subroutine setup_ecrad
!##################################################################################################################
subroutine radintecrad (jlat, jl1, nyrc, nmonc, ndayc, nhouc, nminc)

! Interface of moloch_ecrad.F90 to ecrad-ifs_environment: ECMWF radiation, branch of ecrad v. 1.5
! https://github.com/ecmwf-ifs/ecrad/tree/ifs_environment

! Note:
! in subr. radiation_scheme of ecrad: if the CAMS/MACC aerosol is used (as default) in matrix paerosol, to
! type 8 is added type 1 of matrix bkg_aeros (corresp. to matrix paerosol_old in radiation_scheme), called
! "tropospheric background". In input of radiation_scheme it must be in AOD (aerosol optical depth, m2/kg)
! units. In radiation_scheme, it is converted to mass mixing ratio. Similarly, type 12 of paerosol (not
! among CAMS types) in radiation_scheme is defined as type 6 of bkg_aeros ("stratospheric background").
! Both tropospheric and stratospheric background are defined here using arbitrary analytical function
! (somehow similarly to what is done in IFS) and should be subject to further testing.
! Stratospheric background should be increased in case of volcanic eruptions.
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
! Input variables of this radintecrad subroutine:

! jlat: lat. index. of the vertical slab in long. and height for which radiation is computed.
! jl1:  1st longitude index of the slab.
! nyrc, nmonc, ndayc, nhouc, nminc: time.
! --------------------------------------------------------------------------------
! Input variables of subroutine radiation_scheme:

! yradiation: object to be populated by the setup_radiation_scheme routine (in
! the radiation_setup.F90 module), which must be run first (here through setup_ecrad).
! klon: no. of total points/columns in longitude, set equal to nlonr here.
!     nlonr and nradm are defined in mod_moloch.
!     nradm is defined in moloch.inp (2 for choosing ecrad and also to compute ecrad
!     radiation only at alternate grid points).
! klev: number of levels -  equal to nlev (in mod_moloch).
!     In radiation_scheme, all vertical indexes go from top to bottom, except for
!     plwderivative (see comment in radiation_scheme.F90).
! kaero_bkg: number of background aerosol types (2), defined analytically
!    (before it was the number of aerosol types (6) for Tegen aerosol).
! kaero_cams: number of aerosol types (12) for CAMS aerosol (but the latter has 11 types).
! psolar_irradiance: effective astronomical solar irradiance input, taking into account
!     orbital annual modulation (W/m2).
! pmu0: input, cosine of solar zenith angle.
! ptemperature_skin: tskin (or proxy to skin).
! palbedo_dif: albedo for the different spectral intervals of diffuse short wave rad.;
!     it must include the snow effect.
! palbedo_dir: albedo for the different spectral intervals of direct short wave rad.;
!     depends on fmask and must include the snow effect.
!     Note: as long as only one value for each type of albedo is available from the model,
!     R. Hogan suggests to edit radiation_setup.F90, setting yderad%nsw = 1 (default 6),
!     and setting to zero all values of zwavbound (though not used). The first element of
!     IBAND should be 1 (unchanged). Here below, ksw must be set to 1. Alternatively, the
!     original values of the above variables in radiation_setup.F90 can be left unchanged,
!     ksw=6 here, and all the ksw values of palbedo_dif and palbedo_dir (2nd index) can
!     be prescribed as equal to the available single value of albedo (the result is the same).
! pspectralemiss: longwave spectral emissivity - must comprise longwave emissivity outside
!     the 8-12.5 micron window and longwave emissivity inside the 8-12.5 micron window.
!     Note (R. Hogan): in radiation_setup.F90 the call to yspectplanck%init specifies that
!     there are two boundaries at 8 and 13 microns; index "1" corresponds to wavelengths
!     lower than 8 and larger than 13 microns and index "2" to wavelengths between 8 and 13.
! pccn_land, pccn_sea: cloud nuclei concentration over land and sea, respectively.
!     Units are not SI: cm-3 (see subr. "liquid_effective_radius" called by
!     radiation_scheme). Therefore values of bolam (scalars) and moloch (matrix ncw)
!     must be multipled by 10**-6. They do not depend on vertical levels.
! pgelam: longitude in radians.
! pgemu:  sin(latitude).
! pland_sea_mask: land-sea mask: land (+ sea ice) to liquid sea fraction
!    (i.e. all land or sea ice: 1; all liquid sea: 0). Opposite than in model.
! ppressure: model full (integer) level pressure.
! ptemperature: model full level temperature.
! ppressure_h: model half (semi-integer) level pressure, dim. nlev+1.
! ptemperature_h: model half(semi-integer) level temperature, dim. nlev+1.
!     (See also comment below, before the definition).
! pq: specific humidity.
! pco2: mass concentration of CO2 (computed from co2ppm defined in moloch).
! pch4, pn2o, pno2, pcfc11, pcfc12, phcfc22, pccl4, po3:
!     mass concentrations (mixing ratio) of minor gases, defined below as uniform
!     except for po3 (ozone). May need some updating in time.
! pcloud_frac: cloud fraction.
! pq_liquid, pq_ice: cloud water and cloud ice mass mixing ratios (kg/kg).
! pq_rain, pq_snow: falling rain e falling snow mass mixing ratios (kg/kg).
! bkg_aeros: ad hoc (defined analytically) background aerosol (optical depths m2/kg).
! paerosol: aerosol of CAMS climatology (mass mixing ratio).

! Output variables of subroutine radiation_scheme:

! pflux_sw, pflux_lw: dim. nlev+1: net fluxes (down minus up), sw and lw respectively,
!     on half levels (W/m2), taking clouds into account.
! pflux_sw_clear, pflux_lw_clear: as above, but for clear sky (clouds not considered).
! pflux_sw_dn, pflux_lw_dn: downward surface fluxes, sw and lw respectively.
! pflux_sw_dn_clear, pflux_lw_dn_clear: as above, but for clear sky (clouds not consid.).
! pflux_dir: direct component of surface flux (sw) into a horizontal plane.
! pflux_dir_clear: as above, but for clear sky (clouds not consid.).
! pflux_dir_into_sun: as pflux_dir but into a plane perpendicular to the sun.
! pflux_uv: ultraviolet radiation at the surface.
! pflux_par: photosynthetically active radiation at the surface.
! pflux_par_clear: as above, but for clear sky (clouds not consid.).
! pflux_sw_dn_toa: incident solar flux (W/m2) at the top of the atmosphere.
! pemis_out: diagnosed longwave surface emissivity across the whole spectrum.
! plwderivative: (dim. nlev+1): partial derivative of total-sky longwave upward flux
!     at each level with respect to upward flux at surface (index from bottom to top).
! pswdiffuseband, pswdirectband: surface diffuse and direct downwelling shortwave
!     flux in each shortwave albedo band.
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

use parkind1, only : jprb, jpim  ! defines precision

use ecrad_setup

use mod_moloch, only : nlonr, nradm, nlev, nlevp1, g, cpd, cpv, ps, ph_hyd, swsdtf, ecrad_vis_0, ecrad_irr_0, &
                       t, tskin, myid, corvis, corirr, corrdt, tzer, swsddr, eps, ezer, &
                       q, qcw, qci, qpw, qpi1, qpi2, fcloud, ccw1, ccw2, cci1, cci2,    &
                       emisg1, emisg2, albedo, fsnow, fmask, fice, alsn, co2ppm,   &
                       alont, alatt, cloudt, slopeff, rdecli0, reqtim0
use mod_aerosol
use mod_gases

implicit none

integer :: jlon, jlat, jklev, nyrc, nmonc, ndayc, nhouc, nminc
integer :: klon, klev, kaero_bkg, kaero_cams, ksw, jl, jl1
integer jaer
real :: zfsnow, zdstcp, zomd

! kaero_bkg: no. of background aerosol species (2), to be passed to radiation_scheme for
! further conversion and addition to CAMS aerosol.
! kaero_cams: dimension of paerosol (12) containing CAMS aerosols species (but note that
! CAMS species are 11 - type 12 is defined inside radiation_scheme as stratospheric
! background aerosol, based on type 2 of paerosol_bkg).
! ksw: number of albedo spectral bands (same as yderad%nsw in radiation_setup.F90 -
! ifs default is 6 - see also "Note" above).

parameter (klon=nlonr, klev=nlev, kaero_bkg=2, kaero_cams=12, ksw=1, zomd=cpv/cpd-1.)

real(kind=jprb) :: zalb(klon)
real(kind=jprb) :: psolar_irradiance ! scalar, input of radiation_scheme

! Arrays, input of radiation_scheme

real(kind=jprb) :: bkg_aeros(klon,kaero_bkg,klev), paerosol(klon,klev,kaero_cams) ! note different index order!
real(kind=jprb) :: palbedo_dif(klon,ksw), palbedo_dir(klon,ksw)
real(kind=jprb) :: pland_sea_mask(klon)
real(kind=jprb) :: pspectralemiss(klon,2)
real(kind=jprb) :: pgelam(klon), pgemu(klon), pmu0(klon)
real(kind=jprb) :: pccn_land(klon), pccn_sea(klon)
real(kind=jprb) :: ptemperature_skin(klon)

real(kind=jprb) :: ppressure_h(klon,klev+1), ppressure(klon,klev)
real(kind=jprb) :: pcloud_frac(klon,klev)
real(kind=jprb) :: pq(klon,klev)
real(kind=jprb) :: pq_liquid(klon,klev), pq_ice(klon,klev)
real(kind=jprb) :: pq_rain(klon,klev), pq_snow(klon,klev)
real(kind=jprb) :: ptemperature_h(klon,klev+1), ptemperature(klon,klev)
real(kind=jprb) :: po3(klon,klev)
real(kind=jprb) :: pco2(klon,klev), pch4(klon,klev), pn2o(klon,klev),     &
                   pno2(klon,klev), pcfc11(klon,klev), pcfc12(klon,klev), &
                   phcfc22(klon,klev), pccl4(klon,klev)

! Arrays, output of radiation_scheme

real(kind=jprb) :: pflux_lw_clear(klon,klev+1), pflux_lw(klon,klev+1)
real(kind=jprb) :: pflux_sw_clear(klon,klev+1), pflux_sw(klon,klev+1)

real(kind=jprb) :: pflux_sw_dn(klon)
real(kind=jprb) :: pflux_lw_dn(klon)
real(kind=jprb) :: pflux_sw_dn_clear(klon)
real(kind=jprb) :: pflux_lw_dn_clear(klon)
real(kind=jprb) :: pflux_dir(klon)
real(kind=jprb) :: pflux_dir_clear(klon)
real(kind=jprb) :: pflux_dir_into_sun(klon)
real(kind=jprb) :: pflux_uv(klon)
real(kind=jprb) :: pflux_par(klon)
real(kind=jprb) :: pflux_par_clear(klon)
real(kind=jprb) :: pflux_sw_dn_toa(klon)
real(kind=jprb) :: pemis_out(klon)
real(kind=jprb) :: plwderivative(klon,klev+1)
real(kind=jprb) :: pswdiffuseband(klon,ksw)
real(kind=jprb) :: pswdirectband (klon,ksw)

! Additional variables

integer(kind=jpim) :: klw, jnu, nindat, jk
real(kind=jprb) :: zdegrad, rcodec, rsidec, rday, rsovr, rwsovr, rdeaso, &
                   reqtim, rdecli, rea, rhgmt, ri0, rii0, rpi
real(kind=jprb) :: zairmwg, zno2mwg, zno2

character(len=30) :: str ! solo per plotout
real :: ppp

! Basic constants

rpi = 3.1415926535898_jprb
zdegrad = rpi/180._jprb
rday = 86400._jprb
rea = 149597870000._jprb ! Earth-Sun mean distance
ri0 = 1361._jprb         ! Solar irradiance

!------------------------------------------------------------------
! Define the configuration
!------------------------------------------------------------------

! Astronomical variables, function of date/time

! nindat:  YYYYMMDD date of the simulation, for example 20220701

nindat = nyrc*10000 + nmonc*100 + ndayc

call astronomy(nyrc, nmonc, ndayc, nhouc, nminc, rdecli, reqtim, rdeaso, rday)
! print*, "Subroutine astronomy completed"
! print*

rdecli0 = rdecli  ! used by subr. radint for Geleyn radiation
reqtim0 = reqtim  ! used by subr. radint for Geleyn radiation

rhgmt = nhouc*3600. + nminc*60. ! time of the day in sec rounded to min.
rsovr = reqtim + rhgmt
rwsovr = rsovr*2.0*rpi/rday
rii0 = ri0*rea*rea/(rdeaso*rdeaso)
rcodec = cos(rdecli)
rsidec = sin(rdecli)
psolar_irradiance = rii0

! Geography - sin of latitudes and longitudes in radians

do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
pgemu(jl)  = sin(alatt(jlon,jlat)*zdegrad)
pgelam(jl) = alont(jlon,jlat)*zdegrad
pmu0(jl) = max(0._jprb, rsidec*pgemu(jl)-rcodec*sqrt(1.-pgemu(jl)**2)* &
           cos(pgelam(jl)+rwsovr))
enddo

! ----------------------------------------------------------------------------------------

! Definition of model atmospheric variables

! Hydrostatic pressure at full levels

do jklev = 1, nlev
jk = nlevp1 - jklev
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
ppressure(jl,jk) = .5*(ph_hyd(jlon,jlat,jklev) + ph_hyd(jlon,jlat,jklev+1))
enddo
enddo

! Hydrostatic pressure at half levels

do jklev = 1, nlevp1
jk = nlevp1 + 1 - jklev
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
ppressure_h(jl,jk) = ph_hyd(jlon,jlat,jklev)
enddo
enddo

! Temperature at full levels

do jklev = 1, nlev
jk = nlevp1 - jklev
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
ptemperature(jl,jk) = t(jlon,jlat,jklev)
enddo
enddo

! Temperature at half-levels: at top defined as lev. 1, at bottom as tskin,
! elsewhere is the arithmetic mean.
! See also comments in radiation_scheme: ECMWF defines t_h(nlev+1)=tskin, and
! then uses the arithmetic mean between this temp. and the temp. extrapolated
! from above, i.e. from t_h(nlev) (top of the considered 1st layer above the
! surface) and t(nlev) (middle of the same layer).

do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
ptemperature_h(jl,1) = ptemperature(jl,1)
ptemperature_h(jl,nlevp1) = tskin(jlon,jlat)
ptemperature_skin(jl) = tskin(jlon,jlat)
enddo
do jklev = 2, nlev
do jl = 1, nlonr
ptemperature_h(jl,jklev) = .5*(ptemperature(jl,jklev-1) + ptemperature(jl,jklev))
enddo
enddo

! Matrix bkg_aeros is used to provide analitically_defined background aerosols, in second
! indexes 1 (tropospheric background aerosol) and 2 (stratospheric background aerosol).
! (Note that the same input matrix was also used before to provide the 6 types of Tegen aerosol
! Therefore, for the original radiation_scheme (now must be modified) the second dimension of
! bkg_aerosol, called paerosol_old inside the subroutine, was 6, as for the Tegen aerosol, not 2).
! (Note also the different order of indexes of bkg_aerosol and paerosol).
! The tropospheric background depends on pressure (decays with height) and latitude;
! the stratospheric background depends only on pressure (grows with height in the stratosphere).
! Both are in optical depth units (m2/kg): they are converted to mass mixing ratio in
! radiation scheme.
! Note that aerosol and gas matrices vertical indices go from top to bottom (no reversal).

do jklev = 1, nlev
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
ppp = ppressure(jl,jklev)/100.
bkg_aeros(jl,1,jklev) = .15*(1.1 + tanh((pgemu(jl)-0.2)/.25))*                    & ! tropospheric background
                        ((0.0005 + 0.0067*(1. + tanh((ppp-1000.)/230.)))*ppp/900.)
bkg_aeros(jl,2,jklev) = 0.001*(1. + tanh((-ppp + 180.)/100.))                       ! stratospheric background
enddo
enddo

! Definition of paerosol containing the 11 aerosol CAMS species - the 12th is reserved
! to be defined inside radiation_scheme (to contain stratospheric background aerosol).

! ------------------------------------------------------------------------------------
! Method 2 to define paerosol

do jaer = 1, naer
do jklev = 1, nlev
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
paerosol(jl,jklev,jaer) = aerosol_cams_rd(jl,jlat/2,jklev,jaer)
enddo
enddo
enddo
paerosol(:,:,12) = 1.e-12

! Printouts for check

!if(myid==5.and.jlat==10) then
!print*, "Paerosol in radintecrad"
!do jaer = 1, naer
!print*, jaer, minval(paerosol(:,:,jaer)), maxval(paerosol(:,:,jaer))
!enddo
!endif

!-----------------------------------------------------------------------------------
! Definition of 9 greenhouse gases - 8 of them are derived from file (see subroutines
! gas_def and read_greenh_gases), one (NO2) is not present in the climatology file and
! is defined below as uniform in space and time. Units are mass concentrations.
! ------------------------------------------------------------------------------------
! Method 2 to define the greenhouse gases

! Molecular weights

zairmwg = 28.970_jprb  ! Air molecular weight
zno2mwg = 46.006_jprb  ! NO2 molecular weight
zno2    = 5.e-11_jprb*zno2mwg/zairmwg

do jklev = 1, nlev
do jl = 1, nlonr
pno2(jl,jklev)    = zno2                        ! Nitrogen dioxide
pccl4  (jl,jklev) = gases_rd(jl,jlat/2,jklev,1) ! Carbon tetrachloride
pcfc11 (jl,jklev) = gases_rd(jl,jlat/2,jklev,2) ! Trichlorofluoromethane
pcfc12 (jl,jklev) = gases_rd(jl,jlat/2,jklev,3) ! Dichlorodifluoromethane
pch4   (jl,jklev) = gases_rd(jl,jlat/2,jklev,4) ! Methane
pco2   (jl,jklev) = gases_rd(jl,jlat/2,jklev,5) ! Carbon dioxide
phcfc22(jl,jklev) = gases_rd(jl,jlat/2,jklev,6) ! Chlorodifluoromethane
pn2o   (jl,jklev) = gases_rd(jl,jlat/2,jklev,7) ! Nitrous oxide
po3    (jl,jklev) = gases_rd(jl,jlat/2,jklev,8) ! Ozone
enddo
enddo

!! Printouts for check
!
!if(myid==5.and.jlat==10) then
!print*, "Gas in radintecrad"
!print*, "pno2", minval(pno2), maxval(pno2)
!print*, "pccl4", minval(pccl4), maxval(pccl4)
!print*, "pcfc11", minval(pcfc11), maxval(pcfc11)
!print*, "pcfc12", minval(pcfc12), maxval(pcfc12)
!print*, "pch4", minval(pch4), maxval(pch4)
!print*, "pco2", minval(pco2), maxval(pco2)
!print*, "phcfc22", minval(phcfc22), maxval(phcfc22)
!print*, "pn2o", minval(pn2o), maxval(pn2o)
!print*, "p03", minval(po3), maxval(po3)
!stop
!endif

!-----------------------------------------------------------------------------------

! Cloud condensation nuclei, continental and maritime, in cm-3.
! They are not function of height.

do jl = 1, nlonr
pccn_land(jl) = 1.e9 * 1.e-6  ! cm-3
pccn_sea(jl)  = 1.e8 * 1.e-6  ! cm-3
enddo

! Moisture, clouds, hydrometeors

do jklev = 1, nlev
jk = nlevp1 - jklev
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
pq(jl,jk)          = q(jlon,jlat,jklev)
pcloud_frac(jl,jk) = fcloud(jlon,jlat,jklev)
pq_liquid(jl,jk)   = qcw(jlon,jlat,jklev)
pq_ice(jl,jk)      = qci(jlon,jlat,jklev)
pq_rain(jl,jk)     = qpw(jlon,jlat,jklev)
pq_snow(jl,jk)     = qpi1(jlon,jlat,jklev) + .3* qpi2(jlon,jlat,jklev) ! snow and part of graupel/hail
enddo
enddo

! Surface albedo and emissivity

do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
zfsnow = fsnow(jlon,jlat)

! Change of snow albedo in a range depending on skin temperature

zalb(jl) = albedo(jlon,jlat)*(1.-zfsnow) + alsn(jlon,jlat)*zfsnow
pspectralemiss(jl,1) = emisg1(jlon,jlat)*(1.-zfsnow) + 0.99*zfsnow ! broadband emissivity
pspectralemiss(jl,2) = emisg2(jlon,jlat)*(1.-zfsnow) + 0.99*zfsnow ! emissivity in 8-13 micron window
pland_sea_mask(jl) = 1. - fmask(jlon,jlat) + fice(jlon,jlat)
enddo

! Albedo, direct and diffuse, distributed on the ksw short-wave bands (see "Note" above).
! For direct (parallel) radiation, dependency on solar zenith angle is computed over land
! (Yang et al) and over sea (Taylor et al, as ECMWF).

do jnu = 1, ksw
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
palbedo_dif(jl,jnu) = zalb(jl)      ! albedo for diffuse visible light
if (fmask(jlon,jlat).lt.0.5) then
palbedo_dir(jl,jnu) = min(1., zalb(jl)*(1. + 0.26)/(1. + 2.*0.26*pmu0(jl)))
else
palbedo_dir(jl,jnu) = (1.-pland_sea_mask(jl))*0.037/(1.1*pmu0(jl)**1.4 + 0.15) + &
                      zalb(jl)*pland_sea_mask(jl)
endif
enddo
enddo

call radiation_scheme                                                 &
     (yradiation, 1, nlonr, klon, nlev, kaero_cams,                   &
     psolar_irradiance,                                               &
     pmu0, ptemperature_skin, palbedo_dif, palbedo_dir,               &
     pspectralemiss,                                                  &
     pccn_land, pccn_sea,                                             &
     pgelam, pgemu, pland_sea_mask,                                   &
     ppressure, ptemperature,                                         &
     ppressure_h, ptemperature_h,                                     &
     pq, pco2, pch4, pn2o, pno2, pcfc11, pcfc12, phcfc22, pccl4, po3, &
     pcloud_frac, pq_liquid, pq_ice, pq_rain, pq_snow,                &
     bkg_aeros, paerosol,                                             &
     pflux_sw, pflux_lw, pflux_sw_clear, pflux_lw_clear,              &
     pflux_sw_dn, pflux_lw_dn, pflux_sw_dn_clear, pflux_lw_dn_clear,  &
     pflux_dir, pflux_dir_clear, pflux_dir_into_sun,                  &
     pflux_uv, pflux_par, pflux_par_clear,                            &
     pflux_sw_dn_toa, pemis_out, plwderivative,                       &
     pswdiffuseband, pswdirectband)

do jk = 1, nlev
jklev = nlevp1 - jk
do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
zdstcp = g/(cpd*(1.+zomd*q(jlon,jlat,jklev))*(ppressure_h(jl,jklev+1) - ppressure_h(jl,jklev)))
corrdt(jlon,jlat,jklev) = zdstcp*(pflux_lw(jl,jklev) - pflux_lw(jl,jklev+1) + &
                                  pflux_sw(jl,jklev) - pflux_sw(jl,jklev+1))
enddo
enddo

! Surface fluxes of visible and infrared radiation (positive downward).
! Corvis is the total net sw radiation on topography slopes. 

do jl = 1, nlonr
jlon = jl1 + (jl-1)*nradm
! corvis(jlon,jlat) = pflux_sw(jl,nlev+1) ! total net sw radiation on a flat surface
ecrad_vis_0(jlon,jlat) = pflux_sw(jl,nlev+1) ! total net sw radiation on a flat surface             
swsdtf(jlon,jlat) = pflux_sw_dn(jl)    ! total sky sw radiation
swsddr(jlon,jlat) = pflux_dir(jl)      ! parallel solar sw radiation into a horiz. plane
corvis(jlon,jlat) = (swsdtf(jlon,jlat) - swsddr(jlon,jlat))*(1. - palbedo_dif(jl,1)) + &
                     swsddr(jlon,jlat)*(1. - palbedo_dir(jl,1))*slopeff(jlon,jlat)

! corirr(jlon,jlat) = pflux_lw(jl,nlev+1)

! Tuning (the estimated IR deficit should concern the downward component)

ecrad_irr_0(jlon,jlat) = pflux_lw(jl,nlev+1)
corirr(jlon,jlat) = pflux_lw(jl,nlev+1) + 3.

enddo ! jl

return
end subroutine radintecrad
!##################################################################################################################
subroutine astronomy(nyr, nmon, nday, nhou, nmin, rdecli, reqtim, rdeaso, rday)

! Computes solar declination rdecli (radians), solar time reqtim (seconds) and sun-earth
! distance (metres) rdeaso, using functions extracted from the ECMWF radiation.

! Input:
! Model simulation UTC date/time components (year, month, day, hour, minute)

use parkind1, only : jpim, jprb

implicit none

integer :: nyr, nmon, nday, nhou, nmin
real(kind=jprb) :: rdecli, reqtim, rdeaso
integer(kind=jpim) :: nss, nzzaa, nzzmm
real(kind=jprb) :: rday, rjudat, rtimtr, rea, repsm, zteta, rel, rem, rlls, rllls

! nss: no. of seconds elapsed in the date day (rounded to minute).

nss = nhou*3600 + nmin*60

! The following def. of rtime derived from fcttim.h.
! rtimtr: time in sec. after 12:00 gmt of 1 jan 2000.

nzzaa = nyr - ((1 - sign(1, nmon-3))/2)
nzzmm = nmon + 6*(1 - sign(1, nmon-3))
rjudat = 1720994.5_jprb + real(2-nzzaa/100 + (nzzaa/100)/4      &
         + int(365.25_jprb*real(nzzaa, jprb))                   &
         + int(30.601_jprb*real(nzzmm + 1, jprb)) + nday, jprb)
rtimtr = (rjudat - 2451545._jprb)*rday + real(nss, jprb)

! The following definition of rdecli and reqtim derived from fctast.h.

! rdeaso is the distance Sun-Earth
! rdecli is the declination of the Earth
! reqtim is the equation of time
! orbit of the earth

rea = 149597870000._jprb ! mean Earth-Sun distance (def. in sucst.F90)
repsm = 0.409093_jprb   ! def. in sucst.F90
zteta = rtimtr/(rday*365.25_jprb)
rel = 1.7535_jprb + 6.283076_jprb*zteta
rem = 6.240075_jprb + 6.283020_jprb*zteta
rdeaso = rea*(1.0001_jprb - 0.0163_jprb*sin(rel) + 0.0037_jprb*cos(rel))

! Relative movement sun/earth.

rlls = 4.8951_jprb + 6.283076_jprb*zteta
rllls = 4.8952_jprb + 6.283320_jprb*zteta - 0.0075_jprb*sin(rel) &
        - 0.0326_jprb*cos(rel) - 0.0003_jprb*sin(2._jprb*rel)    &
        + 0.0002_jprb*cos(2._jprb*rel)
rdecli = asin(sin(repsm)*sin(rllls))
reqtim = 591.8_jprb*sin(2.*rlls) - 459.4_jprb*sin(rem)            &
         + 39.5_jprb*sin(rem)*cos(2._jprb*rlls)                   &
         - 12.7_jprb*sin(4._jprb*rlls) - 4.8_jprb*sin(2._jprb*rem)

return
end subroutine astronomy
!##################################################################################################################
subroutine aerosol_cams_def (nmone, ndaye, infx, infy, iflag_iniz)

! Defines and interpolates aerosol CAMS (11 types), to be passed to radiation_scheme (ecrad).
! To be called every 8 days or so.
! Defines the 4-D aerosol_cams matrix, with 11 types of aerosol concentrations, for a specific forecast day
! (nmone and ndaye are defined in moloch).

use mod_moloch, only : nlon, nlat, nlev, nlevp1, gnlon, gnlat, dlon, dlat, ph_hyd, g, &
                       myid, alont, alatt, fmask, gfield, gfield1, nradm, aerosol, aerotot, nstep0

use mod_aerosol

implicit none

#ifdef mpi
  include 'mpif.h'
  integer      :: status(mpi_status_size), ierr, comm
#endif

character(len=50) :: filename
character(len=30) :: str

integer, parameter :: ntot = nlon*nlat
integer, parameter :: ntot_aer_h = nlon_aerp1*nlat_aer, ntot_aer_p = ntot_aer_h*nlev_aer, ntot_aer = ntot_aer_p*naer

! Auxiliary variables

real, dimension(nlon,nlat) :: zlon, zlat ! model grid coordinates in deg.

real, dimension(nlon_rd,nlat_rd) :: zlon_rd, zlat_rd ! model grid coordinates in deg.
real, dimension(nlon_rd,nlat_rd,nlev_aer) :: work_rd  ! for horizontal interpolations
real, dimension(nlon,nlat,nlev_aer) :: work  ! for horizontal interpolations
real, dimension(nlev) :: p_rev  ! reversed model pressure for vert. interpolations
real :: ppp, sss, dp_g

integer :: jlon, jlat, jklev, jk, jaer, nmone, ndaye, iflag_iniz
integer :: jlo, jla, infx, infy, i, j, k

! Model grid true coordinates (t-points) in deg.
! All longitudes must be positive.

zlat = alatt
do jlat = 1,nlat
do jlon = 1,nlon
if(alont(jlon,jlat) >= 0.) then
zlon(jlon,jlat) = alont(jlon,jlat)
else
zlon(jlon,jlat) = alont(jlon,jlat) + 360.
endif
enddo
enddo

if (myid == 0) then ! only the root process reads and manipulates the aerosol original file

! Reading of aerosol and its coordinates (lat, lon, pressure, plus pressure thickness) from the netcdf file.

filename = 'aerosol_cams.txt' ! (link - true filename: aerosol_cams_3d_climatology_47r1.txt)

! p_aer contains integer pressure levels of the aeros. climatology; aeros is referred to the same levels.

call read_aerosol_cams (filename, nmone, ndaye, iflag_iniz)

print *
if (iflag_iniz == 1) print*, 'Aerosol read from file: ', trim(filename)
print*, 'Aerosol updated'

! Conversion of aerosol from mass integrated (kg/m2) to mass concentration, computed by dividing by
! dz and air density, using the hydrostatic eq.: 1/(dz*ro) = g/Dp.

do jaer = 1, naer
aeros_matrix(:,:,:,jaer) = aeros_matrix(:,:,:,jaer)*g/p_delta_aer(:,:,:)
enddo

endif ! myid

! Broadcasting (sharing) of the aeros matrix and of its horiz. and p coordinates to all processes
! (the instructions below must be applied to all processes).

#ifdef mpi
 comm = mpi_comm_world
 call mpi_bcast (lat_aer, nlat_aer,     mpi_real, 0, comm, ierr)
 call mpi_bcast (lon_aer, nlon_aerp1,   mpi_real, 0, comm, ierr)
 call mpi_bcast (p_aer, ntot_aer_p,     mpi_real, 0, comm, ierr)
 call mpi_bcast (aeros_matrix, ntot_aer,mpi_real, 0, comm, ierr)
#endif

! Definition of reduced matrices of coordinates at alternate points of the model grid

do jla = 1, nlat_rd
jlat = 2 + (jla-1)*2
do jlo = 1, nlon_rd
jlon = 2 + (jlo-1)*nradm
zlat_rd(jlo,jla) = zlat(jlon,jlat)
zlon_rd(jlo,jla) = zlon(jlon,jlat)
enddo
enddo

! Horizontal bi-linear interpolation of p_aer to the horiz. model grid (for the vertical interpolation).

call interp_lin_2d_v (p_aer, nlon_aerp1, nlat_aer, lon_aer, lat_aer, zlon_rd, zlat_rd, &
                      ntot_rd, nlev_aer, p_aer_mod_gr_rd)

do jaer = 1, naer

! Horizontal bi-linear interpolation of aerosol from the aerosol grid to the model grid, on the aerosol pressure levels.

call interp_lin_2d_v (aeros_matrix(:,:,:,jaer), nlon_aerp1, nlat_aer, lon_aer, lat_aer, zlon_rd, zlat_rd, &
                      ntot_rd, nlev_aer, work_rd)

! Vertical linear interpolation of aerosol from aerosol pressure levels to model pressure levels (hydrostatic, reversed)
! with constant extrapolation (all on model horizontal grid).

do jla = 1, nlat_rd
jlat = 2 + (jla-1)*nradm
do jlo = 1, nlon_rd
jlon = 2 + (jlo-1)*nradm
do jk = 1, nlev
jklev = nlevp1 - jk
p_rev(jk) = 0.5*(ph_hyd(jlon,jlat,jklev) + ph_hyd(jlon,jlat,jklev+1))
enddo

call interp_lin_1d (nlev_aer, p_aer_mod_gr_rd(jlo,jla,:), work_rd(jlo,jla,:), p_rev(:), &
                    aerosol_cams_rd(jlo,jla,:,jaer), nlev, 0., 0.)
enddo
enddo

! Definition aerosols on the full model grid using data on
! the reduced model grid in radiation schemes at all model vertical levels

do jlat=2,nlat-2
jla=(jlat-2)/2+1
do jlon=2,nlon-2
jlo=(jlon-2)/2+1
aerosol(jlon,jlat,:,jaer) = aerosol_cams_rd(jlo,jla,:,jaer)
enddo
aerosol(1,jlat,:,jaer) = aerosol(2,jlat,:,jaer)
aerosol(nlon-1,jlat,:,jaer) = aerosol(nlon-2,jlat,:,jaer)
aerosol(nlon,jlat,:,jaer) = aerosol(nlon-1,jlat,:,jaer)
enddo
aerosol(:,1,:,jaer) = aerosol(:,2,:,jaer)
aerosol(:,nlat-1,:,jaer) = aerosol(:,nlat-2,:,jaer)
aerosol(:,nlat,:,jaer) = aerosol(:,nlat-1,:,jaer)

! Conversion to optical depth of the model layers.
! dp_g are hydrostatic press. increments centred at full levels.

do jk = 1, nlev
jklev = nlevp1 - jk
dp_g = (ph_hyd(jlon,jlat,jklev) - ph_hyd(jlon,jlat,jklev+1))/g
aerosol(:,:, jklev, jaer) = aerosol(:,:, jklev, jaer)*dp_g
enddo

enddo ! jaer

! Definition of aerotot, a total (single type) aerosol to be used by the Geleyn radiation scheme.
! It is computed from the cams aerosol, here in mass concentration.
! It must be converted to optical depth (of the model levels, not of the aerosol levels).
! The extinction coefficients (of the order 1000.), needed for the conversion to optical depths, are
! varied here in order to obtain profiles of total aerosol values approximating those of Tegen aerosol,
! for which Geleyn radiation scheme was tested.

! Aerotot matrix must be defined for all grid points - so first the total aerosol on the original aerosol
! grid is defined; below the horizontal and vertical interpolation to model grid are made.

aerotot_matrix(:,:,:) = 250.*(aeros_matrix(:,:,:,2) + aeros_matrix(:,:,:,3)) +                        &
                        500.*(aeros_matrix(:,:,:,4) + aeros_matrix(:,:,:,5) + aeros_matrix(:,:,:,6)) + &
                       5000.*(aeros_matrix(:,:,:,7) + aeros_matrix(:,:,:,8))                         + &
                      10000.*(aeros_matrix(:,:,:,9) + aeros_matrix(:,:,:,10))                        + &
                       8000.* aeros_matrix(:,:,:,11)

! Interpolation of aerotot_matrix to the full model grid, in order to define aerotot used by
! the Geleyn radiation scheme.

! Horizontal bi-linear interpolation of p_aer to the (full) horiz. model grid (for the vertical interpolation).

call interp_lin_2d_v (p_aer, nlon_aerp1, nlat_aer, lon_aer, lat_aer, zlon, zlat, ntot, nlev_aer, p_aer_mod_gr)

! Horizontal bi-linear interpolation of aerotot_matrix to the (full) model grid, on the aerosol pressure levels.

call interp_lin_2d_v (aerotot_matrix(:,:,:), nlon_aerp1, nlat_aer, lon_aer, lat_aer, zlon, zlat, &
                      ntot, nlev_aer, work)

! Vertical linear interpolation of aerotot_matrix from aerosol pressure levels to model pressure levels with constant
! extrapolation (all on model horizontal grid).

do jlat = 1, nlat
do jlon = 1, nlon
do jk = 1, nlev
jklev = nlevp1 - jk
p_rev(jk) = .5*(ph_hyd(jlon,jlat,jklev) + ph_hyd(jlon,jlat,jklev+1))
enddo

call interp_lin_1d (nlev_aer, p_aer_mod_gr(jlon,jlat,:), work(jlon,jlat,:), p_rev(:), &
                    aerotot(jlon,jlat,:), nlev, 0., 0.)
enddo
enddo

! Conversion to optical depth of the model layers.
! dp_g are hydrostatic press. increments centred at full levels.

do jk = 1, nlev
jklev = nlevp1 - jk
do jlat = 1, nlat
do jlon = 1, nlon
dp_g = (ph_hyd(jlon,jlat,jklev) - ph_hyd(jlon,jlat,jklev+1))/g
aerotot(jlon,jlat,jk) = aerotot(jlon,jlat,jk)*dp_g
enddo
enddo
enddo

! Addition of the analytically defined tropospheric and stratospheric background aerosols (already in
! optical depth units) that are added to cams aerosol in radiation_scheme and are defined in
! radintecrad (matrix bkg_aeros).

do jk = 1, nlev
jklev = nlevp1 - jk
do jlat = 1, nlat
do jlon = 1, nlon
ppp = 0.5*(ph_hyd(jlon,jlat,jklev) + ph_hyd(jlon,jlat,jklev+1))/100.
sss = sin(zlat(jlon,jlat)*3.141593/180.)
aerotot(jlon,jlat,jk) = aerotot(jlon,jlat,jk) + .15*(1.1 + tanh((sss-0.2)/.25))*     &
                        ((0.0005 + 0.0067*(1. + tanh((ppp-1000.)/230.)))*ppp/900.) + &
                        0.001*(1. + tanh((-ppp + 180.)/100.))
enddo
enddo
enddo
!
!! Plot of selected levels of aerotot and total optical depth
!
!    call collect (fmask, gfield1)
!    str = 'aerotot(2)'
!    call collect (aerotot(1:nlon,1:nlat,2), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot(5)'
!    call collect (aerotot(1:nlon,1:nlat,5), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot(10)'
!    call collect (aerotot(1:nlon,1:nlat,10), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot(20)'
!    call collect (aerotot(1:nlon,1:nlat,20), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot(40)'
!    call collect (aerotot(1:nlon,1:nlat,40), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot(nlev-5)'
!    call collect (aerotot(1:nlon,1:nlat,nlev-5), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot(nlev)'
!    call collect (aerotot(1:nlon,1:nlat,nlev), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!    str = 'aerotot total'
!    call collect (sum(aerotot, 3), gfield)
!    if (myid.eq.0) call plotout (gfield, gfield1, gnlon, gnlat, str, 99)
!
!!$  call mpi_finalize (ierr)
!    stop

return
end subroutine aerosol_cams_def
!############################################################################################################
subroutine read_aerosol_cams (filename, date_month, date_day, flag_read)

! Reads aerosol 3d climatology matrix in ecrad format.
! 11 aerosol species are defined, with annual cycle (one value for each month, attributed to day 15).
! Outputs: lat_aer, lon_aer, p_aer, p_delta_aer, aeros_matrix (in module mod_aerosol).
! Geographical coordinates are in degrees.
! Care: latitudes go from +90 to -90! There is no wraparound in longitude in original data
! (long. from 0. to 357.). One latitude is added to output vectors to repeat Greenwich.
! Half-level pressure from top to bottom (small to high values). The smallest half-level pressure is
! 0.2 hPa (20 Pa).
! The highest pressure correponds to surface pressure. Therefore, integer level pressure is computed as
! arithmetic mean and put into p_aer.
! Half-level delta pressure is the pressure increment attributed to integer pressure levels.
! Aerosol (mass integrated over layers between two half-pressure levels) is attributed to integer
! pressure levels.
! Outputs p_aer, p_delta_aer and aeros are computed after linear interpolation in time from mid-month values.

! CAMS aerosol types:
!   1 Sea_Salt_bin1
!   2 Sea_Salt_bin2
!   3 Sea_Salt_bin3
!   4 Mineral_Dust_bin1
!   5 Mineral_Dust_bin2
!   6 Mineral_Dust_bin3
!   7 Organic_Matter_hydrophilic
!   8 Organic_Matter_hydrophobic
!   9 Black_Carbon_hydrophilic
!  10 Black_Carbon_hydrophobic
!  11 Sulfates

    use mod_aerosol, only : nlon_aer, nlat_aer, nlev_aer, naer, nlon_aerp1,    &
                            lat_aer, lon_aer, p_aer, p_delta_aer, aeros_matrix, &
  nmon=>ntime, hlev_pressure, hlev_pressure_delta, &
  aerosol01_rd, aerosol02_rd, aerosol03_rd, aerosol04_rd, aerosol05_rd, &
  aerosol06_rd, aerosol07_rd, aerosol08_rd, aerosol09_rd, aerosol10_rd, &
  aerosol11_rd

    implicit none

    character(len=50), intent(in) :: filename
    integer :: date_month, date_day, flag_read, iunit_inp=31, ierr_open, i, j, jj, k, m, month1, month2

    integer, dimension(nmon) :: month
    real, dimension(nlon_aer) :: lon
    real, dimension(nlat_aer) :: lat  ! original latitudes (from 90 to -90)
    real, dimension(nlev_aer) :: lev

    real, dimension(nlon_aer, nlat_aer, nlev_aer, nmon) :: var_aer
    real, dimension(nlon_aerp1, nlat_aer, nlev_aer) :: p2
    real, dimension(nlon_aerp1, nlat_aer, nlev_aer) :: p_delta2
!    real, dimension(nlon_aer, nlat_aer, nlev_aer, naer, nmon) :: aer_matrix ! not necessary if only 2 month are chosen
    real, dimension(nlon_aerp1, nlat_aer, nlev_aer, naer) :: aeros2
    real :: w1, w2, dlon

    if (flag_read /= 0) then

! Reading of input data file

      open (iunit_inp, file=filename, status='old', form='formatted', iostat=ierr_open)
      if (ierr_open /= 0) then
        print *,'Radition parameters setup in subroutine read_aerosol_cams: not found input file ',trim(filename),' ,stop'
        stop
      endif

 100 format(10e16.8)

      read (iunit_inp, 100) lat(:)
      read (iunit_inp, 100) lon(:)

      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, hlev_pressure(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, hlev_pressure_delta(:,:,:,:))

      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol01_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol02_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol03_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol04_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol05_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol06_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol07_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol08_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol09_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol10_rd(:,:,:,:))
      call rd_arr4d (iunit_inp, nlon_aer, nlat_aer, nlev_aer, nmon, aerosol11_rd(:,:,:,:))

      close (iunit_inp)

      print *
      print *,'Radiation parameter setup: aerosol climatological data read from ',trim(filename)

! Inversion of latitudes for output lat_aer

      do j = 1, nlat_aer
      jj = nlat_aer - j + 1
      lat_aer(j) = lat(jj)
      enddo

      do m = 1, nlon_aer
      lon_aer(m) = lon(m)
      enddo
      dlon = lon(2) - lon(1)
      lon_aer(nlon_aerp1) = lon(nlon_aer) + dlon  ! wraparound of longitudes

    endif ! input data file reading

!    print*, "Latitudes"
!    print*, lat_aer
!    print*, "min., max. lat", minval(lat_aer), maxval(lat_aer)
!    print*

!    print*, "Longitudes"
!    print*, lon_aer
!    print*, "min., max. lon", minval(lon_aer), maxval(lon_aer)
!    print*

! p and deltap depend on grid point (bottom values follow the orography) and month

!        print*,  "Half_level_pressure (conv. to hPa)"
!        print*, hlev_pressure(1, 1, :, 1)/100. ! stampa in hPa
!        print*

!        print*, "Half_level_delta_pressure (conv. to hPa)"
!        print*, hlev_pressure_delta(1, 1, :, 1)/100. ! print in hPa
!        print*

! Linear interpolation in time - the variability of no. of days in each month is neglected

        if(date_day.lt.15) then
          month1 = date_month - 1
          if(month1==0) month1 = 12
          w2 = (date_day + 15.)/30.
        else
          month1 = date_month
          w2 = (date_day - 15.)/30.
        endif
        month2 = month1 + 1
        if(month2==13) month2 = 1
        w1 = 1. - w2

! Extracting aerosol only for the two monts to be used for the interpolation in time

        do k = 1, nlev_aer
        do j = 1, nlat_aer
        jj = nlat_aer - j + 1
        do m = 1, nlon_aer
        aeros_matrix(m,j,k, 1) = aerosol01_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 1) = aerosol01_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 2) = aerosol02_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 2) = aerosol02_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 3) = aerosol03_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 3) = aerosol03_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 4) = aerosol04_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 4) = aerosol04_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 5) = aerosol05_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 5) = aerosol05_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 6) = aerosol06_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 6) = aerosol06_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 7) = aerosol07_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 7) = aerosol07_rd(m,jj,k,month2) ! inversion of latitudes        aeros_matrix(m,j,k, 8) = aerosol08_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 8) = aerosol08_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k, 9) = aerosol09_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k, 9) = aerosol09_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k,10) = aerosol10_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k,10) = aerosol10_rd(m,jj,k,month2) ! inversion of latitudes
        aeros_matrix(m,j,k,11) = aerosol11_rd(m,jj,k,month1) ! inversion of latitudes
        aeros2      (m,j,k,11) = aerosol11_rd(m,jj,k,month2) ! inversion of latitudes
        end do
        end do
        end do

        aeros_matrix(nlon_aerp1,:,:,:) = aeros_matrix(1,:,:,:) ! wraparound in longitude
        aeros2      (nlon_aerp1,:,:,:) = aeros2      (1,:,:,:) ! wraparound in longitude

! Extracting pressure and delta_pressure values only for the two months to be used for the interpolation in time

        do k = 2, nlev_aer
        do j = 1, nlat_aer
        jj = nlat_aer - j + 1
        do m = 1, nlon_aer
        p_aer(m,j,k) = 0.5*(hlev_pressure(m,jj,k,month1) + hlev_pressure(m,jj,k-1,month1)) ! inversion of latitudes
        p2   (m,j,k) = 0.5*(hlev_pressure(m,jj,k,month2) + hlev_pressure(m,jj,k-1,month1)) ! inversion of latitudes
        end do
        end do
        end do
        do j = 1, nlat_aer
        jj = nlat_aer - j + 1
        do m = 1, nlon_aer
        p_aer(m,j,1) = 0.5*hlev_pressure(m,jj,1,month1) ! inversion of latitudes - pressure at top is 0.
        p2   (m,j,1) = 0.5*hlev_pressure(m,jj,1,month2) ! inversion of latitudes - pressure at top is 0.
        end do
        end do

        p_aer(nlon_aerp1,:,:) = p_aer(1,:,:) ! wraparound in longitude
        p2   (nlon_aerp1,:,:) = p2   (1,:,:) ! wraparound in longitude

        do k = 1, nlev_aer
        do j = 1, nlat_aer
        jj = nlat_aer - j + 1
        do m = 1, nlon_aer
        p_delta_aer(m,j,k) = hlev_pressure_delta(m,jj,k,month1) ! inversion of latitudes
        p_delta2   (m,j,k) = hlev_pressure_delta(m,jj,k,month2) ! inversion of latitudes
        end do
        end do
        end do
        p_delta_aer(nlon_aerp1,:,:) = p_delta_aer(1,:,:) ! wraparound in longitude
        p_delta2   (nlon_aerp1,:,:) = p_delta2   (1,:,:) ! wraparound in longitude

        aeros_matrix = w1*aeros_matrix + w2*aeros2
        p_aer = w1*p_aer + w2*p2
        p_delta_aer = w1*p_delta_aer + w2*p_delta2

return
end subroutine read_aerosol_cams
!############################################################################################################
subroutine gas_def (nmone, ndaye, infx, infy, iflag_iniz)

! Defines and interpolates greenhouse gas (8 gases) climatological data (lat.-press., annual cycle),
! to be passed to radiation_scheme (ecrad).
! To be called every 8 days or so.
! Defines the 4-D gases matrix, with 11 types of aerosol concentrations, for a specific forecast day
! (nmone and ndaye are defined in moloch).

use mod_moloch, only : nlon, nlat, nlev, nlevp1, gnlon, gnlat, dlon, dlat, ph_hyd, &
                       myid, alont, alatt, fmask, gfield, gfield1, nradm, co2ppm, ozon

use mod_gases

implicit none

#ifdef mpi
  include 'mpif.h'
  integer      :: status(mpi_status_size), ierr, comm
#endif

character(len=50) :: filename
character(len=30) :: str

integer, parameter :: ntot = nlon*nlat
integer, parameter :: ntot_gas_h = nlon_gas*nlat_gasp2, ntot_gas_p = ntot_gas_h*nlev_gas, &
                      ntot_gas = ntot_gas_p*ngas
integer :: infx, infy, iflag_iniz, k

! Auxiliary variables

real, dimension(nlon,nlat) :: zlon, zlat ! model grid coordinates in deg.

real, dimension(nlon_rd,nlat_rd) :: zlon_rd, zlat_rd ! model grid coordinates in deg.
real, dimension(nlon_rd,nlat_rd,nlev_gas) :: work_rd  ! for horizontal interpolations
real, dimension(nlev) :: p_rev  ! reversed hydrostatic model pressure for vert. interpolations
real :: zairmwg, zcl4mwg, zc11mwg, zc12mwg, zch4mwg, zco2mwg, zc22mwg, zn2omwg, zo3mwg

integer :: jlon, jlat, jklev, jk, jgas, nmone, ndaye
integer :: jlo, jla

! Model grid true coordinates (t-points) in deg.
! All longitudes must be positive.

zlat = alatt
do jlat = 1,nlat
do jlon = 1,nlon
if(alont(jlon,jlat) >= 0.) then
zlon(jlon,jlat) = alont(jlon,jlat)
else
zlon(jlon,jlat) = alont(jlon,jlat) + 360.
endif
enddo
enddo

if (myid == 0) then ! only the root process reads and manipulates the gas original file

! Reading of gases and their coordinates from the netcdf file.

filename = 'greenh_gases.txt' ! (link - true filename: greenhouse_gas_climatology_46r1.txt)

! Definition of the fictitiuos longitudes in degrees, to define 2-d coordinates and to cover the
! globe with wraparound.

lon_gas(1) = 0.
lon_gas(2) = 360.

! p_gas contains pressure levels of the gas climatology; gas_matrix is referred to the same levels.

call read_greenh_gases (filename, nmone, ndaye, iflag_iniz)

print*, 'Greenhouse gases read from file: ', trim(filename)

! Conversion from volumetric to mass concentration. Only for the root process.

! Molecular weights

zairmwg =  28.970    ! Air
zcl4mwg = 153.8230   ! Carbon tetrachloride
zc11mwg = 137.3686   ! Trichlorofluoromethane
zc12mwg = 120.9140   ! Dichlorodifluoromethane
zch4mwg =  16.043    ! Methane
zco2mwg =  44.011    ! Carbon dioxide
zc22mwg =  86.4690   ! Chlorodifluoromethane
zn2omwg =  44.013    ! Nitrous oxide
zo3mwg  =  47.9982   ! Ozone

! Note that ecrad (radiation_scheme) requires in input also zno2 (Nitrogen dioxide), not included in this file.

! do jgas = 1, ngas
! write(*,'(i2, a, 3es12.4)') jgas, " Vol. max., surf. max., surf. mean", maxval(gas_matrix(1,:,:,jgas)), &
!          maxval(gas_matrix(1,:,nlev_gas,jgas)), sum(gas_matrix(1,:,nlev_gas,jgas))/nlat_gasp2
! enddo

gas_matrix(:,:,:,1) = zcl4mwg/zairmwg*gas_matrix(:,:,:,1) ! ccl4   Carbon tetrachloride
gas_matrix(:,:,:,2) = zc11mwg/zairmwg*gas_matrix(:,:,:,2) ! cfc11  Trichlorofluoromethane
gas_matrix(:,:,:,3) = zc12mwg/zairmwg*gas_matrix(:,:,:,3) ! cfc12  Dichlorodifluoromethane
gas_matrix(:,:,:,4) = zch4mwg/zairmwg*gas_matrix(:,:,:,4) ! ch4    Methane
gas_matrix(:,:,:,5) = zco2mwg/zairmwg*gas_matrix(:,:,:,5) ! co2    Carbon dioxide
gas_matrix(:,:,:,6) = zc22mwg/zairmwg*gas_matrix(:,:,:,6) ! hcfc22 Chlorodifluoromethane
gas_matrix(:,:,:,7) = zn2omwg/zairmwg*gas_matrix(:,:,:,7) ! n2o    Nitrous oxide
gas_matrix(:,:,:,8) = zo3mwg /zairmwg*gas_matrix(:,:,:,8) ! o3     Ozone

! Updates of some of the greenhouse gas concentrations (valid for 2022-2023), based on mean surface
! values available in the climatology file (see dump of the netcdf file and also surface values in
! comments of read_greenh_gases). The numerator digits below are the updated concentration, the
! denominator digits are the surface mean (reference) values in the climatology file.
! Other gases are considered nearly constant in time.

gas_matrix(:,:,:,2) = 2.30/2.63  *gas_matrix(:,:,:,2)  ! cfc11  Trichlorofluoromethane
gas_matrix(:,:,:,3) = 5.00/5.36  *gas_matrix(:,:,:,3)  ! cfc12  Dichlorodifluoromethane
gas_matrix(:,:,:,4) = 1.92/1.81  *gas_matrix(:,:,:,4)  ! ch4    Methane
gas_matrix(:,:,:,5) = co2ppm/385.*gas_matrix(:,:,:,5)  ! co2    Carbon dioxide - co2ppm from model
gas_matrix(:,:,:,7) = 3.34/3.18  *gas_matrix(:,:,:,7)  ! n2o    Nitrous oxide

endif ! myid

! Broadcasting (sharing) of the gas matrix and of its horiz. and p coordinates to all processes
! (the instructions below must be applied to all processes).

#ifdef mpi
 comm = mpi_comm_world
 call mpi_bcast (lat_gas,    nlat_gasp2, mpi_real, 0, comm, ierr)
 call mpi_bcast (lon_gas,    nlon_gas,   mpi_real, 0, comm, ierr)
 call mpi_bcast (p_gas,      ntot_gas_p, mpi_real, 0, comm, ierr)
 call mpi_bcast (gas_matrix, ntot_gas,   mpi_real, 0, comm, ierr)
#endif

! Definition of reduced marices at alternate points of the model grid

do jla = 1, nlat_rd
jlat = 2 + (jla-1)*2
do jlo = 1, nlon_rd
jlon = 2 + (jlo-1)*nradm
zlat_rd(jlo,jla) = zlat(jlon,jlat)
zlon_rd(jlo,jla) = zlon(jlon,jlat)
enddo
enddo

! Horizontal bi-linear interpolation of pressure

call interp_lin_2d_v (p_gas, nlon_gas, nlat_gasp2, lon_gas, lat_gas, zlon_rd, zlat_rd, &
                      ntot_rd, nlev_gas, p_gas_mod_gr_rd)

do jgas = 1, ngas

! Horizontal bi-linear interpolation of gases from the gas grid to the reduced model grid, on the gas pressure levels.

call interp_lin_2d_v (gas_matrix(:,:,:,jgas), nlon_gas, nlat_gasp2, lon_gas, lat_gas, &
                      zlon_rd, zlat_rd, ntot_rd, nlev_gas, work_rd)

! Vertical linear interpolation of gases from gas pressure levels to model pressure levels

do jla = 1, nlat_rd
jlat = 2 + (jla-1)*2
do jlo = 1, nlon_rd
jlon = 2 + (jlo-1)*nradm
do jk = 1, nlev
jklev = nlevp1 - jk
p_rev(jk) = 0.5*(ph_hyd(jlon,jlat,jklev) + ph_hyd(jlon,jlat,jklev+1))
enddo
call interp_lin_1d (nlev_gas, p_gas_mod_gr_rd(jlo,jla,:), work_rd(jlo,jla,:), p_rev(:), &
                    gases_rd(jlo,jla,:,jgas), nlev, 0., 0.)
enddo
enddo

enddo ! jgas

jgas = 8 ! ozon

! Definition ozon on the full model grid using data on
! the reduced model grid in radiation schemes at all model vertical levels

do jlat=2,nlat-2
jla=(jlat-2)/2+1
do jlon=2,nlon-2
jlo=(jlon-2)/2+1
ozon(jlon,jlat,:) = gases_rd(jlo,jla,:,jgas)
enddo
ozon(1,jlat,:) = ozon(2,jlat,:)
ozon(nlon-1,jlat,:) = ozon(nlon-2,jlat,:)
ozon(nlon,jlat,:) = ozon(nlon-1,jlat,:)
enddo
ozon(:,1,:) = ozon(:,2,:)
ozon(:,nlat-1,:) = ozon(:,nlat-2,:)
ozon(:,nlat,:) = ozon(:,nlat-1,:)

end subroutine gas_def
!############################################################################################################
subroutine read_greenh_gases (filename, date_month, date_day, flag_read)

! Reads greenhouse gases 2d (lat.-pressure) climatology from netcdf file obtained from ECMWF and
! to be used in ecrad (https://confluence.ecmwf.int/display/ECRAD).
! 8 greenhouse gases are defined, with annual cycle (one value for each month, attributed to day 15).
! Pressure levels are not function of time or space. The pressure interval is from 0.02 hPa to 998.8 hPa;
! therefore extrapolation below is necessary.

! Output (in module mod_gases): lat_gas (latitudes, modified to include poles), p_gas (level,
! constant in lon., lat. and time), gas_matrix (8 gas types, depending on latitude, levels and
! interpolated in time for the specific date).
! Gas volumetric concentrations are computed after linear interpolation in time from mid-month values.

! Note that the order of indexes of multidimension arrays must be the opposite of that declared
! in the dump of the necdf file!

! Care: latitude values from the netcdf file are not exactly equidistant and do not reach the poles.
! The mean lat. step from j=2 to j=63 is approximately 2.79 (85.0899658 x 2 / 61).
! But between j=1 and j=2 (and between j=63 and j=64) dlat is 3.151268.
! The extreme lat. values are -/+ 88.2412338, therefore orig. latitudes do not include the poles.
! Hence, the latitude values are made constant and 2 points (one at each extreme) are
! added to include the poles. It is assumed/defined that, in lat_gas, there are 66 points (65 intervals)
! in latitude, with dlat=2.79, covering the interval from -90.675 to + 90.675. Gas values at the poles are
! extrapolated constant.

! Greenhouse gases (volume mixing ratios), in the order stored in gas_matrix (last index):
! 1: ccl4   Carbon tetrachloride;    surface_mean = 8.828245e-11.
! 2: cfc11  Trichlorofluoromethane;  surface_mean = 2.629572e-10; to be updated in time  (230. ppt = 2.3e-10 in 2022).
! 3: cfc12  Dichlorodifluoromethane; surface_mean = 5.359619e-10; to be rescaled in time (500. ppt = 5.0e-10 in 2022).
! 4: ch4    Methane;                 surface_mean = 1.806921e-06; to be rescaled in time (1.92e-6 in 2022).
! 5: co2    Carbon dioxide;          surface_mean = 385.3293e-06; to be rescaled in time (422.e-6 in 2023).
! 6: hcfc22 Chlorodifluoromethane;   surface_mean = 1.699329e-10.                        (260. ppt = 2.6e-10 in 2022).
! 7: n2o    Nitrous oxide;           surface_mean = 3.17996e-07; to be rescaled in time  (334. ppb = 3.34e-7 in 2022).
! 8: o3     Ozone;                   surface_mean = 2.5507e-08.

! Note that ecrad (radiation_scheme) requires in input also zno2 (Nitrogen dioxide), not included in this file.

    use mod_gases, only : nlon_gas, nlat_gas, nlat_gasp2, nlev_gas, ngas, lat_gas, p_gas, gas_matrix, &
 nmon=>ntime, lat_gas_rd, p_gas_rd, &
 gas1_rd, gas2_rd, gas3_rd, gas4_rd, gas5_rd, gas6_rd, gas7_rd, gas8_rd

    implicit none

    character(len=50), intent(in) :: filename

    integer :: date_month, date_day, flag_read, iunit_inp=31, ierr_open, month1, month2, i, j

    real, dimension(nlat_gas) :: lat
    real, dimension(nlev_gas) :: pressure
    real, dimension(nlat_gas, nlev_gas, ngas) :: gas1, gas2
    real, dimension(nlat_gas, nlev_gas, nmon) :: work
    real :: w1, w2, dlat


    if (flag_read /= 0) then

! Reading of input data file

      open (iunit_inp, file=filename, status='old', form='formatted', iostat=ierr_open)

      if (ierr_open /= 0) then
        print *,'Radition parameters setup in subroutine read_greenh_gases: not found input file ',trim(filename),' ,stop'
        stop
      endif

 100 format(10e16.8)

      read (iunit_inp, 100) lat_gas_rd(:)
      read (iunit_inp, 100) p_gas_rd(:)

      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas1_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas2_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas3_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas4_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas5_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas6_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas7_rd(:,:,:))
      call rd_arr3d (iunit_inp, nlat_gas, nlev_gas, nmon, gas8_rd(:,:,:))

      close (iunit_inp)

      print *
      print *,'Radiation parameter setup: Greenhause gas data read from ',trim(filename)

    endif ! input data file reading      

! Linear interpolation in time - the variability of no. of days in each month is neglected

        if(date_day.lt.15) then
          month1 = date_month - 1
          if(month1==0) month1 = 12
          w2 = (date_day + 15.)/30.
        else
          month1 = date_month
          w2 = (date_day - 15.)/30.
        endif
        month2 = month1 + 1
        if(month2==13) month2 = 1
        w1 = 1. - w2

! Extracting gases only for the two months to be used for the interpolation in time
! Note that variables (nvar) are from 1 to 11, whuile gas types (8) start from nvar = 4.

      gas1(:,:,1) = gas1_rd(:,:,month1)
      gas2(:,:,1) = gas1_rd(:,:,month2)

      gas1(:,:,2) = gas2_rd(:,:,month1)
      gas2(:,:,2) = gas2_rd(:,:,month2)

      gas1(:,:,3) = gas3_rd(:,:,month1)
      gas2(:,:,3) = gas3_rd(:,:,month2)

      gas1(:,:,4) = gas4_rd(:,:,month1)
      gas2(:,:,4) = gas4_rd(:,:,month2)

      gas1(:,:,5) = gas5_rd(:,:,month1)
      gas2(:,:,5) = gas5_rd(:,:,month2)

      gas1(:,:,6) = gas6_rd(:,:,month1)
      gas2(:,:,6) = gas6_rd(:,:,month2)

      gas1(:,:,7) = gas7_rd(:,:,month1)
      gas2(:,:,7) = gas7_rd(:,:,month2)

      gas1(:,:,8) = gas8_rd(:,:,month1)
      gas2(:,:,8) = gas8_rd(:,:,month2)

      do j = 1, nlat_gas
      gas_matrix(1,j+1,:,:) = w1*gas1(j,:,:) + w2*gas2(j,:,:)
      p_gas(1,j+1,:) = p_gas_rd(:)
      enddo

! Redefinition/regolarization of latitudes at constant intervals, addition of extreme
! values to cover the poles, and definition of values at the additional latitudes
! (see comments at the beginning).

      dlat = 2.79
      do j = 1, nlat_gasp2
      lat_gas(j) = -90.675 +(j-1)*dlat
!      if(j==1 .or. j==nlat_gasp2) write(*,'(a,i4,f10.3)') " Redefined and orig. latit. ", j, lat_gas(j)
!      if(j>=2 .and. j<=nlat_gasp2 -1)  write(*,'(a,2(i4,f10.3))') " Redefined and orig. latit. ", j, lat_gas(j), j-1, lat(j-1)
      enddo

      p_gas(1,1,:) = p_gas(1,2,:)
      p_gas(1,nlat_gasp2,:) = p_gas(1,nlat_gasp2-1,:)
      gas_matrix(1,1,:,:) =  gas_matrix(1,2,:,:)
      gas_matrix(1,nlat_gasp2,:,:) =  gas_matrix(1,nlat_gasp2-1,:,:)

! Definition of the fictitious additional longitudes of p_gas and gas_matrix (for the horizontal interpolations).

      do j = 2, nlon_gas
      p_gas(j,:,:) = p_gas(1,:,:)
      gas_matrix(j,:,:,:) = gas_matrix(1,:,:,:)
      enddo

return
end subroutine read_greenh_gases
!############################################################################################################
subroutine rd_arr4d (iunit, nx, ny, nz, ni4, arr)

! Read 4d real array in simple binary format from input unit <iunit>

implicit none

integer :: iunit, nx, ny, nz, ni4, k, n
real, dimension(nx,ny,nz,ni4) :: arr

 do n = 1,ni4
   do k =1,nz
     read (iunit, 100) arr(1:nx,1:ny,k,n)
   enddo
 enddo

 100 format(10e16.8)

return
end subroutine rd_arr4d
!############################################################################################################
subroutine rd_arr3d (iunit, nx, ny, nz, arr)

! Read 3d real array in simple binary format from input unit <iunit>

implicit none

integer :: iunit, nx, ny, nz, k
real, dimension(nx,ny,nz) :: arr

 do k =1,nz
   read (iunit, 100) arr(1:nx,1:ny,k)
 enddo

 100 format(10e16.8)

return
end subroutine rd_arr3d
!############################################################################################################
subroutine interp_lin_2d_v (a,nx,ny,xi,yi,xo,yo,ntot,nliv,f)

!  Horizontal bi-linear interpolation between 2-D grids
!  (derived from interp_spline_2d in common_routines).

!  Vector version of output f (2-d), used to interpolate nliv levels of input matrix a (3-d),
!  defined on the same horizontal grid, in order to speed up the computation of horizontal
!  interpolation of 3-d matrices, avoiding the multiple computation of parameters depending
!  on horizontal coordinates.

!  Version to interpolate from a regular grid in input with
!  prescribed values defined in a(nx,ny,nliv) and with coordinates in xi and yi
!  (but note that only xi(1), xi(2), yi(1) and yi(2) are used to recompute the
!  coordinates of the regular grid) to points of coordinates xo,yo.
!  Output values defined in matrix f(ntot,nliv).

!  Points of the output grid must not be external to the area of the input grid.

 implicit none

 real :: a(nx,ny,nliv), xi(nx), yi(ny), xo(ntot), yo(ntot), f(ntot,nliv)
 real :: dx, dy, dxr, dyr, dxyr, x, y, f1, f2
 integer :: n, nx, ny, ntot, i, j, ip1, jp1, k, nliv

 dx = xi(2) - xi(1)
 dy = yi(2) - yi(1)
 dxr = 1./dx
 dyr = 1./dy
 dxyr = dxr*dyr

 do n = 1, ntot

 i = int((xo(n) - xi(1))*dxr + 1.0)
 j = int((yo(n) - yi(1))*dyr + 1.0)

! Check that output grid coordinates are internal

 if(i.lt.1.or.i.gt.(nx).or.j.lt.1.or.j.gt.(ny)) then
 write(*,*) "Point to be interpolated in subr. interp_lin_2d_v external to input grid:"
 print*, "  n,  i, j,     xo(n),    xi(1),    yo(n),   yi(1)"
 write(*,'(3i4,4f10.4)') n, i, j, xo(n), xi(1), yo(n), yi(1)
 print*, "Stop."
 stop
 endif

 ip1 = min(i+1, nx)
 jp1 = min(j+1, ny)

 x = (xo(n) - xi(i))*dxr
 y = (yo(n) - yi(j))*dyr

 do k = 1, nliv
 f1 = a(i,j,k) + x*(a(ip1,j,k) - a(i,j,k))
 f2 = a(i,jp1,k) + x*(a(ip1,jp1,k) - a(i,jp1,k))
 f(n,k) = f1 + y*(f2-f1)
 enddo  ! k

 enddo  ! n

 return
end subroutine interp_lin_2d_v
!############################################################################################################
subroutine interp_lin_1d (npi, xi, g, x, f, nval, ex1, ex2)

!  Interpolates linearly in one dimension (derived from interp in common_routines).
!  Extrapolates out of the interval where the input funtion g is defined.

!  Input:  function g defined at coordinates xi.
!          g(1:npi) values at irregular but strictly growing coordinates xi(1:npi).
!  Output: f(1:nval) interpolated values at arbitrary coordinates x(1:nval).

!  ex1: param. determining extrapolation for x < xi(1).
!  ex2: param. determining extrapolation for x > xi(npi).
!  If ex1=0 or ex2=0, constant value extrapolation is used at corresponding extreme.
!  If ex1=1 or ex2=1, linear extrapolation is used at corresponding extreme.
!  Intermediate values of ex1 and ex2 give intermediate extrapolation values.

  implicit none

 real, dimension(npi) :: xi, g
 real, dimension(nval) :: x, f
 real :: ex1, ex2, fm, xm, fp, xp, delx, delx1, delx2
 integer :: npi, nval, j, jval, ir

 do jval = 1, nval

!  2 cases of extrapolation

 if(x(jval).lt.xi(1)) then
   f(jval) = g(1) + ex1*(g(1)-g(2))/(xi(1)-xi(2)) * (x(jval)-xi(1))
   cycle
 elseif (x(jval).ge.xi(npi)) then
   f(jval) = g(npi) + ex2*(g(npi)-g(npi-1))/(xi(npi)-xi(npi-1)) * (x(jval)-xi(npi))
   cycle
 endif

 ir = 0

!  IR is a reference index determining the interpolation interval
!  The interpolation expression is applied also if X=XI(J)

 do j = 1, npi
 if (x(jval).ge.xi(j)) ir = ir + 1
 enddo

 fm     = g(ir)
 xm     = xi(ir)
 fp     = g(ir+1)
 xp     = xi(ir+1)
 delx   = xp - xm
 delx1  = x(jval) - xm
 delx2  = xp - x(jval)

 f(jval) = (fm*delx2 + fp*delx1)/delx

 enddo

 return
end subroutine interp_lin_1d
!############################################################################################################
