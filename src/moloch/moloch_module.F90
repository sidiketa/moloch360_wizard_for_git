! Version 26.1.0
!-----------------------------------------------------------

    module mod_moloch

    include 'dimensions.inc'

!    integer, parameter :: gnlon=1154, gnlat=1154, nlev=60, nlevg=7
!    integer, parameter :: nprocsx=12, nprocsy=16

! pochva --->
    integer, parameter :: nlev_snow=11
! <---

    real    :: dtstep=30., dtstepa, ddamp=0.15, hrun=24., hist=3., hist_full_res=24., &
               hbound=1., hdiag=0.25, srad=480., htop=0.92, mswshf=60., mslfilter=0.5, &
               hrst=12., hback=-0.1, hspray=-0.5, xsorg=10., ysorg=45., nudging_time=14400.
    integer :: nbl=8, nbc, nradm=2, nconvtype=1, nstep, nstep0, nadv=3, nsound=4, nhist, ntsbou, ndrunt, &
               ntsrad, ntop, ntswshf, mhfr=1, nstep_sl_filter, &
               nhist_full_res, ntnudg, nrst, nxspray=70, nyspray=70, nzspray=50
    logical :: nlbfix=.false., nlmic2=.false., nlana=.true., nlradar=.false., nlclimate=.false., nlrst=.false., &
 nltwice=.false., nlhdiff=.false., nlsnudg=.false., nlord=.false.
    namelist /model/ dtstep, nadv, nsound, nbl, nradm, nconvtype, hrun, hist, hist_full_res, hbound, hdiag, &
                     mhfr, srad, mslfilter, htop, &
                     nlmic2, nlbfix, nlana, &
                     mswshf, ddamp, nlbfix, nlana, nlord, &
                     nsnudg, nlradar, nltwice, nlhdiff, nlclimate, nlrst, &
                     hrst, hback, hspray, nxspray, nyspray, nzspray, xsorg, ysorg

    integer, parameter :: nlon = (gnlon-2)/nprocsx+2, nlat = (gnlat-2)/nprocsy+2, &
                          km=gnlon/40, lm=gnlat/40
    integer, parameter :: nlonm1 = nlon-1, nlatm1 = nlat-1, nlevp1 = nlev+1, nbuffer = 2*max(nlon,nlat)*nlev
    integer, parameter :: ntype_aerosol = 6 ! defined in subroutine aerdef, must be eqaul to kaer variable in subroutine radintec,
! or in subroutine radiat_init (if ecmwf radiation scheme is not available)
!    integer, parameter :: nst_old = 15, nvt_old = 14  !  nst # of soil types; nvt # of vegetation types.
    integer, parameter :: nst = 31, nvt = 22  !  nst # of soil types; nvt # of vegetation types.
    integer            :: nyrin, nmonin, ndayin, nhouin, nminin
    integer, parameter :: nlonr  = nlon/2-1
    real               :: dlon, dlat, alon0, alat0, x0, y0, h, a0, b0, dx, dy, dz, dt, &
                          co2ppm, rdecli0, rdecli, reqtim0, reqtim
    real,    parameter :: yliv = 2834170.5, yliw = 333560.5, ylwv = yliv-yliw, tzer = 273.15, pzer = 1.e5, ezer = 611.,  &
                          rd = 287.05, rv = 461.51, eps = rd/rv, cpd = 1004.6, cvd = cpd-rd, cpv = 1869.46, cw = 4186.8, &
                          ci = cw/2., gamma = cpd/cvd, rdrcp = rd/cpd, a = 6371.e3, g = 9.807, omega = 7.292e-5,         &
                          pi = 3.14159265, tkemin = 1.e-9, qccrit = 2.2e-4, cvv = cpv-rv, rdrcv = rd/cvd
    real,    parameter :: bcldwat = 0.40e-3, bcldice = 0.08e-3  ! limits of cloud water and ice at lateral boundaries
!!!    real,    parameter :: alsn    = .71    ! mean snow albedo (except over glaciers)
    real,    parameter :: radarmval = 0.   ! radar reflectivity (dbz) min. value (from -200 to 0)
    integer, dimension(50)        :: nfdr, nfdr0, nfdrr
    real, dimension(100)          :: pdr, pdr0, pdrr
    real, dimension(256)          :: bndrel
    real, dimension(nlev)         :: ffilt
    real, dimension(nlevg)        :: d, lev_soil
    real, dimension(nlat)         :: fmyu, fmyv, clv, hxt, tang
    real, dimension(nlon,nlat)    :: alont, alatt, fcorio, hx, hy, ps, fmask, phig, orogvar, roscdm, &
                                     roscdt, rgm, rgmd, rgq, albedo, emisg1, emisg2, alsn, &
                                     prectot, precconv, precsolid, raini, snowi, raicon, snocon, &
                                     snow, fsnow, bvf, tskin, qskin, &
                                     cloudt, hflux, qflux, frirr, frvis, frvisr, swsdtf, swsddr, &
                                     fveg, lai, proot, veg_rough, &
                                     deriv, qveg, fwetl, fvegs, cw1, cw2, cw3, ustar, tstar, qstar, cla1,  &
                                     runoff, runoff_tot, dfrvis, dfrirr, slopeff, snowfor,                      &
                                     fice, fice_rd, iceth, iceth_rd, zdtg, lapse_rate,                          &
                                     hsnc, fsnowmax, tetavs, &
                                     fices, pbl, gust, gust_max, &
                                     albedo_soil_dry, albedo_soil_wet, albedo_veg,                              &
                                     emiss1_soil_dry, emiss1_soil_wet, emiss1_veg,                              &
                                     emiss2_soil_dry, emiss2_soil_wet, emiss2_veg
    real, dimension(nlon,nlat,nst+1)  :: suolo
    real, dimension(nlon,nlat,nvt+1)  :: vegeta
    real, dimension(gnlon,gnlat)      :: gfield, gfield1
    real, dimension(nlon,nlat,nlevg)  :: tg, qg, qgice
    real, dimension(nlon,nlat,nlev)   :: tvirt, ro, fmz, u, v, t, p, q, qcw, qci, qpw, qpi1, qpi2, div2,      &
                                         ub1, vb1, tb1, pb1, qb1, qcwb1, qcib1, ub2, vb2, tb2, pb2, pf,       &
                                         qb2, qcwb2, qcib2, rradar, dtdt, ut, vt, wt, tket, ncw, nci, fcloud, &
                                         zeta, pai, tetav, qsatw, chm, dqdt, dqcwdt, dqcidt, dqpwdt, dqpi1dt
    real, dimension(nlon,nlat,nlevp1) :: w, s, wb1, wb2, fmzh, wwkw, tke, cvm, mlz, prandtl, rich, tetavh, ph_hyd
!    real, dimension(nlon,nlat,nlevp1) :: deltaw
    integer, dimension(nlon,nlat) :: level_snowfall

! pochva --->

    integer, dimension(nlon,nlat) :: mask_soil, ind_lev_soil_h_bottom, ind_lev_soil_w_bottom
    real, dimension(nlon,nlat)    :: kturb_surf_m, kturb_surf_h, kturb_surf_q,  flh_specif, flh_latent, fl_wv, &
                                     h_lev_bottom, fl_rain, fl_snow, fl_rad_tot, &
                                     fl_heat_soil_bottom, fl_water_soil_bottom, fl_runoff, fl_runoff_tot, &
                                     cwvflux, cfl_heat_soil_bottom, cfl_water_soil_bottom, &
                                     tg_surf, qg_surf, fice_soil_surf, snow_dirt, &
                                     tgclim, qgclim, &
                                     water_table_depth, tg_bottom, qg_rel_bottom, qg_rel_surf_approx
    real, dimension(nlon,nlat,20)  :: kturb_surf_m_mem, kturb_surf_h_mem, kturb_surf_q_mem
    real, dimension(nlon,nlat,nlev_snow) :: snow_lev, snow_t, snow_fice, snow_age, snow_melt_age, snow_dens
    real(4), dimension(nlon,nlat,nlevg) :: qsoil_max, qsoil_min, c_soil, rho_soil, &
                                           psi_soil, kw_soil, par_b_soil, par_c_soil, &
                                           qsrel_wilt, qsrel_ref, &
                                           fice_soil
    real, parameter :: valmiss=-9999.
    real :: lai_max
    integer :: flag_pochva_initial=1, flag_pochva_par_change=0, flag_surf_flux=0

! if flag_surf_flux = 1, then surface turbulent heat and water vapor fluxes are defined by surface layer scheme,
! if flag_surf_flux = 0, then surface turbulent heat and water vapor fluxes are defined by soil scheme.
! Suggesting: use flag_surf_flux=0 for time step over 45 s for numerical stability

! <---

! Surface cumulated fields

    real, dimension(nlon,nlat) :: cswfl, clwfl, cshflux, clhflux, t2min, t2max, ws10max, rad_sw_down, rad_sw_down_shf, &
                                  shf_accum, lhf_accum, qf_accum

! Additional surface fields in shf

    real, dimension(nlon,nlat) :: qprectot=0., qprecsolid=0.

! For "interpolation" of wind, temp. and humidity at prescribed levels of geometric height (m)
! above and/or below the earth surface

    integer, parameter :: n_std_lev_atm = 5, n_std_lev_soil = 0
    integer, dimension(nlon,nlat) :: n_std_lev_sl
    real(4), dimension(n_std_lev_atm) :: std_lev_atm=(/2., 10., 50., 80., 100./)
    real(4), dimension(n_std_lev_soil) :: std_lev_soil
    real(4), dimension(nlon,nlat,n_std_lev_atm) :: t_std_lev, u_std_lev, v_std_lev, q_std_lev, rh_std_lev, td_std_lev
    real(4), dimension(nlon,nlat,n_std_lev_soil) :: tg_std_lev, qg_std_lev

! costants used in computing partial pressures at saturation

    real, parameter :: ccw1=(cpv-cw)/rv, ccw2=ylwv/tzer/rv-ccw1, cci1=(cpv-ci)/rv, cci2=yliv/tzer/rv-cci1

! mpi veriables

    integer :: myid=0, iprocs=1, infx=1, infy=1, supx, supy, &
               ip_e=-1, ip_n=-1, ip_s=-1, ip_w=-1, ip_null=-1, &
               comm_row=0, comm_col=0, row_color=0, col_color=0

! Convection scheme parameters

    integer :: conv_fl=0 ! convection parametrisation flag, 1 - Kain-Fritsch, 2 - Tiedtke
    real, dimension(nlon,nlat,nlev)   :: anu3d ! for filtering associated with conv. prec.
    real, dimension(nlon,nlat,nlev)   :: dudt, dvdt ! only for Tiedtke cumulus friction

! Radiation schemes parameters

    integer, parameter                :: mcica = 0
    real, dimension(nlon,nlat)        :: corvis, corirr, gelvis, gelirr, ecrad_vis_0, ecrad_irr_0
    real, dimension(nlon,nlat,nlev)   :: corrdt, geldt
    integer :: imhf=0, ishf=0, irf=0, inst_spray=0

    real, dimension(nlon,nlat,nlev) :: aerotot ! aerosol for Geleyn
!  ECRAD --->
    integer, parameter :: ntaer = 12 ! aerosol types number in CAMS climatology:
! 1-3 Sea salt, 4-6 Boucher desert dust,
! 7 Hydrophilic organic matter, 8 Hydrophobic organics,
! 9-10 Hydrophobic black carbon, 11 Ammonium sulphate,
! 12 Inactive SO2
! <---
! Rad. ECMWF 2012 --->
!    integer, parameter :: ntaer = 6 ! aerosol types number in ECMWF 2012 parametrisation
! <---
    real, dimension(nlon,nlat,nlev,ntaer) :: aerosol
    real, dimension(nlon,nlat,nlev) :: ozon

    contains

    function rdeno (t1, t2, t3, t4)   ! in WAF scheme
    real rdeno, t1, t2, t3, t4, zzden
    zzden = t3-t4
    rdeno = (t1-t2)/sign(max(abs(zzden),1.e-15),zzden)
    end function rdeno

    function gzita (zita)    ! Decay function
    gzita = 1. -a0*(zita/h)-(3.-2.*a0)*(zita/h)**2 +(2.-a0)*(zita/h)**3
    end function gzita

    function gzitap (zita)   ! Derivative of decay function
    gzitap = (-a0-(6.-4.*a0)*(zita/h) +(6.-3.*a0)*(zita/h)**2)/h
    end function gzitap

    function bzita (zita)    ! Stretching function
    bzita = b0 + (1.-b0)*(zita/h)
    end function bzita

    function bzitap (zita)   ! Derivative of stretching function
    bzitap = (1.-b0)/h
    end function bzitap

    end module mod_moloch
