module convection_tiedtke_mol

! ---------------------------------------------------------------------------------------------------------------
! Modif. Andrea, 28/10/2025

! Notare che se si vuole cambiare il valore del tempo di riaggiustamento convettivo 
! (ad es. per aumentarlo per lasciare spazio alla convezione esplicita) è meglio 
! non agire su rtau (in setup_tiedtke) ma ridefinire direttamente tau(n) più sotto, 
! in quanto la sua dipendenza da rtau è limitata. 

! La variabile dtc non era definita nell'originale (in RegCM e' il timestep convettivo).
! Aggiunta come 5° argomento di ntiedtke e dichiarato real.

! Eliminate le variabili in output di ntiedtke che non si usano. Di conseguenza,
! modificati gli attributi tipo intent(out) nelle variabili che non sono più tra gli
! argomenti (lasciate commentate le righe originali).

! Sostituiti i "do concurrent" con "do" normali perchè non compatibili con ifort
! (mentre lo sono con gfortran e ifx).

! Modificate leggermente le costanti termodinamiche per renderle consistenti con quelle di moloch.
! Eliminate alcune costanti non usate.

! Eliminata la moltiplicaz. finale di mflxr e mflxs (flussi di rain e snow) per 1.e-3 - così le unità dichiarate sono
! quelle corrette kg/(m^2*s e nell'interfaccia non si deve rimoltiplicare per 1.e3.

! Notare che ph e geo corrispondono alla press. e al geop. sui livelli interi;
! pf e geof corrispondono alla press. e al geop. sui livelli semi-interi.

! Tent... teni sono tendenze (derivate temporali); mflxr e mflxs sono flussi di precipitazione solida e liquida,
! quindi devono essere moltiplicati per dtc per avere la precip. finale alla superficie
! (livello nk+1).

! Alcune unità di misura nei commenti non sono corrette.

! Se lmfdudv = .false., non si calcolano le tendenze di u e v (ma, probabilmente per ragioni numeriche,
! non equivale esattamente ad azzerarle).
! ---------------------------------------------------------------------------------------------------------------

  implicit none

  private

  public :: setup_tiedtke , ntiedtke

  real , parameter :: rhow = 1000.0     ! Water density
  real , parameter :: tzero = 273.15    ! Zero Celsius
  real , parameter :: rgas = 287.05     ! Dry air gas constant
  real , parameter :: rvap = 461.51     ! Water vapour gas constant (as rv in moloch)
  real , parameter :: ep1 = rvap/rgas - 1.0 ! 0.6077769 - ep in bolam
  real , parameter :: egrav = 9.807     ! Gravity acceleration
  real , parameter :: regrav = 1.0/egrav
  real , parameter :: cpd = 1004.6      ! Const. press. specific heat dry air
  real , parameter :: rcpd = 1.0/cpd

  real , parameter :: wlhf = 3.33560e5   ! Latent heat of fusion
  real , parameter :: wlhs = 2.8341705e6 ! Latent heat of sublimation
  real , parameter :: wlhv = wlhs-wlhf   ! Latent heat vaporization

  real , parameter :: rwlhv = 1.0/wlhv
  real , parameter :: rwlhf = 1.0/wlhf
  real , parameter :: rwlhs = 1.0/wlhs
  real , parameter :: stdp = 101315.0    ! Reference pressure

  real , parameter :: c1es = 611.        ! Constants for saturation
  real , parameter :: c2es = c1es*rgas/rvap
  real , parameter :: c3les = 17.40      ! Tetens in bolam
  real , parameter :: c3ies = 22.45      ! Tetens in bolam
  real , parameter :: c4les = 33.65      ! Tetens in bolam
  real , parameter :: c4ies = 0.75       ! Tetens in bolam
  real , parameter :: c5les = c3les*(tzero-c4les)
  real , parameter :: c5ies = c3ies*(tzero-c4ies)
  real , parameter :: c5alvcp = c5les*wlhv*rcpd
  real , parameter :: c5alscp = c5ies*wlhs*rcpd
  real , parameter :: wlhvocp = wlhv*rcpd
  real , parameter :: wlhsocp = wlhs*rcpd
  real , parameter :: wlhfocp = wlhf*rcpd
  real , parameter :: cpowlhv = cpd*rwlhv
  real , parameter :: cpowlhs = cpd*rwlhs
  real , parameter :: cpowlhf = cpd*rwlhf
  real , parameter :: rtwat = tzero

  real , parameter :: rtber = tzero-5.0
  real , parameter :: rtice = tzero-23.0
  real , parameter :: mpcrt = rtice+(rtwat-rtice)/sqrt(2.0)
  real , parameter :: rtwat_rtice_r = 1.0/(rtwat-rtice)

  real , parameter :: p00 = 100000.0
  real , parameter :: mathpi = 3.1415926
  real , parameter :: rcrit = 13.5          ! CCN critical radius
!  real , parameter :: rprc_lnd = 1.4e-3     ! conv. coeff. from cloud water LND
!  real , parameter :: rprc_lnd = 9.0e-3     ! conv. coeff. from cloud water LND - Paolo Stocchi
  real , parameter :: rprc_lnd = 3.0e-3     ! conv. coeff. from cloud water LND - Andrea
!  real , parameter :: rprc_ocn = 1.4e-3     ! conv. coeff. from cloud water OCN
!  real , parameter :: rprc_ocn = 3.0e-3     ! conv. coeff. from cloud water OCN - Paolo Stocchi
  real , parameter :: rprc_ocn = 3.0e-3     ! conv. coeff. from cloud water OCN - Andrea
  real , parameter :: entshalp = 2.0        ! shallow entr. factor for entrorg
  real , parameter :: entrpen_lnd = 1.75e-3 ! Entr. rate for penet. convection
  real , parameter :: entrpen_ocn = 1.75e-3 ! Entr. rate for penet. convection
  real , parameter :: detrpen_lnd = 0.75e-4 ! Detr. rate for penet. convection
  real , parameter :: detrpen_ocn = 0.75e-4 ! Detr. rate for penet. convection
  real , parameter :: entrdd = 3.0e-4       ! Entrainment rate for cumulus downdrafts
  real , parameter :: rhebc_lnd = 0.8       ! Critical rh below cloud for evaporation
!  real , parameter :: rhebc_lnd = 0.5       ! Critical rh below cloud for evaporation - Paolo Stocchi
  real , parameter :: rhebc_ocn = 0.8       ! Critical rh below cloud for evaporation
!  real , parameter :: rhebc_ocn = 0.6       ! Critical rh below cloud for evaporation - Paolo Stocchi
  real , parameter :: rcuc_lnd = 0.05       ! Convective cloud cover for rain evap.
  real , parameter :: rcuc_ocn = 0.05       ! Convective cloud cover for rain evap.
  real , parameter :: rcpec_lnd = 5.55e-5   ! Coeff. rain evaporation below cloud
  real , parameter :: rcpec_ocn = 5.55e-5   ! Coeff. rain evaporation below cloud

  logical, parameter :: ccn_available = .false.
!  logical, parameter :: ccn_available = .true.
  logical, parameter :: lmfpen    = .true.  ! penetrative conv is switched on
!  logical, parameter :: lmfpen    = .false.  ! penetrative conv is switched off
  logical, parameter :: lmfmid    = .true.  ! midlevel conv is switched on
!  logical, parameter :: lmfmid    = .false.  ! midlevel conv is switched off
  logical, parameter :: lmfdd     = .true.  ! cumulus downdraft is switched on
!  logical, parameter :: lmfdd     = .false.  ! cumulus downdraft is switched off
  logical, parameter :: lepcld    = .true.  ! prognostic cloud scheme is on
  logical, parameter :: lmfdudv   = .true.  ! cumulus friction is switched on
!  logical, parameter :: lmfdudv   = .false. ! cumulus friction is switched off
  logical, parameter :: lmfscv    = .true.  ! shallow convection is switched on
  logical, parameter :: lmfuvdis  = .true.  ! use kinetic energy dissipation
  logical, parameter :: lmftrac   = .false. ! chemical tracer transport is on
  logical, parameter :: lmfsmooth = .false. ! smoot of mass fluxes for tracers
  logical, parameter :: lmfwstar  = .false. ! Grant w* closure for shallow conv
!  logical, parameter :: lmfwstar  = .true. ! Grant w* closure for shallow conv - Paolo Stocchi

  real , parameter :: rkap = 0.4
  real , parameter :: qsmax = 0.5
  real , parameter :: cwdrag = (3.0/8.0)*0.506/0.200

  real :: rtau
  real :: rmfcfl ! Massflux multiple of cfl stability criterium (defined in setup_tiedtke)
  integer :: nk350 , nk060 , nk950 ! defined in setup_tiedtke

  ! Mass flux solver for momentum (1) or no (0)
  real , parameter :: rmfsoluv = 1.0
  ! Mass flux solver for T and q (1) or no (0)
  real , parameter :: rmfsoltq = 1.0
  ! Mass flux solver for tracer (1) or no (0)
  real , parameter :: rmfsolct = 1.0

  ! Use CFL mass flux limit (1) or absolute limit (0)
  real , parameter :: rmflic = 1.0
  ! Value of absolut mass flux limit
  real , parameter :: rmflia = 0.0

  ! Relaxation time for melting of snow
  real , parameter :: rtaumel = 5.0*3600.0*1.5

  ! Updraught velocity perturbation for implicit (m/s)
  real , parameter :: ruvper = 0.3

  ! Maximum allowed cloud thickness for shallow cloud (Pa)
  real , parameter :: rdepths = 4.0e4

  ! Fractional massflux for downdrafts at lfs
  real , parameter :: rmfdeps = 0.3

  ! Max massflux value
  real , parameter :: cmfcmax = 1.0
  ! Min massflux value (for safety)
  real , parameter :: cmfcmin = 1.0e-10

  real , parameter :: almostzero = 1.0e-20

  contains

  subroutine setup_tiedtke(smax,kz,pmean)
    implicit none
    integer , intent(in) :: smax
    integer , intent(in) :: kz
    real , dimension(kz) , intent(in) :: pmean
    integer :: k
    rtau = 1.0+264.0/real(smax)
    !rtau = 1.0+528.0/real(smax)
    rtau = min(3.0,rtau)
    if ( smax >= 511 ) then
      rmfcfl = 3.0
    else
      rmfcfl = 5.0
    end if
    nk350 = kz
    nk060 = 1
    nk950 = kz
    do k = kz , 2 , -1
      if ( pmean(k)/pmean(kz)*stdp >= 350.e2 ) nk350 = k
      if ( pmean(k)/pmean(kz)*stdp >=  60.e2 ) nk060 = k
      if ( pmean(k)/pmean(kz)*stdp >= 950.e2 ) nk950 = k
    end do
  end subroutine setup_tiedtke
  !
  ! This routine computes the physical tendencies of the prognostic
  ! variables t,q,u,v and tracers due to convective processes.
  ! Processes considered are: convective fluxes, formation of precipitation,
  ! evaporation of falling rain below cloud base, saturated cumulus downdrafts.
  !
  ! Parameterization is done using a massflux-scheme.
  !
  !  (1) Define constants and parameters
  !  (2) Specify values (t,q,qs...) at half levels and
  !      initialize updraft- and downdraft-values
  !  (3) Calculate cloud base and specify cloud base massflux from
  !      PBL moisture budget
  !  (4) Do cloud ascent in absence of downdrafts
  !  (5) Do downdraft calculations:
  !      (A) Determine values at lfs
  !      (B) Determine moist descent
  !      (C) Recalculate cloud base massflux considering the
  !          effect of downdrafts
  !  (6) Do final cloud ascent
  !  (7) Do final adjusments to convective fluxes
  !      Do evaporation in subcloud layer
  !  (8) Calculate increments of t and q
  !  (9) Calculate increments of u and v
  !
!  subroutine ntiedtke(n1,n2,np,nk,ldland,                           &
!                      t,q,u,v,qctot,omega,qhfl,ahfs,ph,pf,geo,geof, &
!                      tent,tenq,tenu,tenv,tenl,teni,                &
!                      ldcum,ktype,kcbot,kctop,kbotsc,ldsc,          &
!                      tu,qu,lu,mflxr,mflxs,rain,mfu,mfd,            &
!                      lude,mfude_rate,mfdde_rate,cape,              &
!                      ntrac,qtrac,tenc,ccn,cvrainout)

  subroutine ntiedtke(n1,n2,np,nk,dtc,ldland,                       &
                      t,q,u,v,qctot,omega,qhfl,ahfs,ph,pf,geo,geof, &
                      tent,tenq,tenu,tenv,tenl,teni,                &
                      mflxr,mflxs,ntrac,ccn)

    implicit none
    integer , intent(in) :: np    ! number of points
    integer , intent(in) :: nk    ! number of levels
    integer , intent(in) :: n1    ! start point
    integer , intent(in) :: n2    ! end point
    integer , intent(in) :: ntrac ! number of tracers
    real    , intent(in) :: dtc

    ! Land/sea mask flag (true for land, false for sea)
    logical , dimension(np) , intent(in) :: ldland
    !-----------------------------------------------------
    ! ::::::::::: Input atmospheric condition ::::::::::::
    !-----------------------------------------------------
    ! Temperature K
    real , dimension(np,nk) , intent(in) :: t
    ! Water Vapor Specific Humidity kg/kg
    real , dimension(np,nk) , intent(in) :: q
    ! U wind m/s
    real , dimension(np,nk) , intent(in) :: u
    ! V wind m/s
    real , dimension(np,nk) , intent(in) :: v
    ! Total (Liquid + Ice) Mixing ratio kg/kg
    real , dimension(np,nk) , intent(in) :: qctot
    ! Vertical Pressure Pa/s
    real , dimension(np,nk) , intent(in) :: omega
    ! Turbulent moisture flux kg/(m^2*s)
    real , dimension(np,nk+1) , intent(in) :: qhfl
    ! Turbulent sensible heat flux W/(m^2*s)    ! W/m^2 ???
    real , dimension(np,nk+1) , intent(in) :: ahfs
    ! Pressure Pa
    real , dimension(np,nk) , intent(in) :: ph
    ! Pressure on sigma levels Pa
    real , dimension(np,nk+1) , intent(in) :: pf
    ! Geopotential m^2/s^2
    real , dimension(np,nk) , intent(in) :: geo
    ! Geopotential m^2/s^2 on sigma levels
    real , dimension(np,nk+1) , intent(in) :: geof
    ! Tracer Mixing ratio kg/kg
!    real , dimension(np,nk,ntrac) , intent(in) :: qtrac
    real , dimension(np,nk,ntrac) :: qtrac
    ! Cloud condensation nuclei #
    real , dimension(np,nk) , intent(in) :: ccn
    !-----------------------------------------------------
    ! ::::::::::::::: Output Tendencies ::::::::::::::::::
    !-----------------------------------------------------
    ! Temperature  tendency K/s
    real , dimension(np,nk) , intent(inout) :: tent
    ! Specific humidity tendency kg/(kg*s)
    real , dimension(np,nk) , intent(inout) :: tenq
    ! U wind m/s^2
    real , dimension(np,nk) , intent(inout) :: tenu
    ! V wind m/s^2
    real , dimension(np,nk) , intent(inout) :: tenv
    ! Tracer mixing ratio tendency kg/(kg*s)
!    real , dimension(np,nk,ntrac) , intent(inout) :: tenc
    real , dimension(np,nk,ntrac) :: tenc
    ! Cloud liquid water mixing ratio tendency kg/(kg*s)
    real , dimension(np,nk) , intent(out) :: tenl
    ! Ice water mixing ratio tendency kg/(kg*s)
    real , dimension(np,nk) , intent(out) :: teni
    ! Detrained liquid water kg/(m^2*s)
!    real , dimension(np,nk) , intent(out) :: lude
    real , dimension(np,nk) :: lude
    ! Cumulus activation flag
!    logical , dimension(np) , intent(out) :: ldcum
    logical , dimension(np) :: ldcum
    ! Type of cumulus convection
!    integer , dimension(np) , intent(out) :: ktype
    integer , dimension(np) :: ktype
    ! Bottom level of cumulus cloud
!    integer , dimension(np) , intent(out) :: kcbot
    integer , dimension(np) :: kcbot
    ! Top level of cumulus cloud
!    integer , dimension(np) , intent(out) :: kctop
    integer , dimension(np) :: kctop
    ! Bottom level of shallow cumulus cloud
!    integer , dimension(np) , intent(out) :: kbotsc
    integer , dimension(np) :: kbotsc
    ! Shallow cumulus flag
!    logical , dimension(np) , intent(out) :: ldsc
    logical , dimension(np) :: ldsc
    ! Updraft temperature K
!    real , dimension(np,nk) , intent(out) :: tu
    real , dimension(np,nk) :: tu
    ! Updraft Water Vapor specific humidity kg/kg
!    real , dimension(np,nk) , intent(out) :: qu
    real , dimension(np,nk) :: qu
    ! Updraft Cloud Liquid Water mixing ratio kg/kg
!    real , dimension(np,nk) , intent(out) :: lu
    real , dimension(np,nk) :: lu
    ! Rainfall Production in updraft ! (units?)
!    real , dimension(np,nk) , intent(out) :: cvrainout
    real , dimension(np,nk) :: cvrainout
    ! Rain Mass Flux kg/(m^2*s)
    real , dimension(np,nk+1) , intent(out) :: mflxr
    ! Snow Mass Flux kg/(m^2*s)
    real , dimension(np,nk+1) , intent(out) :: mflxs
    ! Total precipitation produced in convective updrafts ! (units?)
!    real , dimension(np) , intent(out) :: rain
    real , dimension(np) :: rain
    ! Massflux updrafts kg/(m^2*s)
!    real , dimension(np,nk) , intent(out) :: mfu
    real , dimension(np,nk) :: mfu
    ! Massflux downdrafts kg/(m^2*s)
!    real , dimension(np,nk) , intent(out) :: mfd
    real , dimension(np,nk) :: mfd
    ! Massflux updrafts rate kg/(m^3*s)
!    real , dimension(np,nk) , intent(out) :: mfude_rate
    real , dimension(np,nk) :: mfude_rate
    ! Massflux downdrafts rate kg/(m^3*s)
!    real , dimension(np,nk) , intent(out) :: mfdde_rate
    real , dimension(np,nk) :: mfdde_rate
    ! Convective available potential energy J/kg
!    real , dimension(np) , intent(out) :: cape
    real , dimension(np) :: cape
    !-----------------------------------------------------
    ! ::::::::::::::::: Local Variables ::::::::::::::::::
    !-----------------------------------------------------
    ! Vertically averaged updraught velocity m/s
    real , dimension(np) :: wmean
    ! Increment of dry static energy J/(kg*s)
    real , dimension(np,nk) :: penth
    ! Saturation mixing ratio kg/kg
    real , dimension(np,nk) :: qs
    ! Temperature on full sigma levels (where massfluxes are computed) K
    real , dimension(np,nk) :: tf
    ! Mixing ratio on full sigma levels kg/kg
    real , dimension(np,nk) :: qf
    ! Saturation mixing ratio on full sigma levels kg/kg
    real , dimension(np,nk) :: qsf
    ! Temperature in Downdrafts K
    real , dimension(np,nk) :: td
    ! Mixing ratio in downdrafts kg/kg
    real , dimension(np,nk) :: qd
    ! Flux of dry static energy in updrafts J/(m^2*s)
    real , dimension(np,nk) :: mfus
    ! Flux of dry static energy in downdrafts J/(m^2*s)
    real , dimension(np,nk) :: mfds
    ! Flux of humidity in updrafts kg/(m^2*s)
    real , dimension(np,nk) :: mfuq
    ! Flux of humidity in downdrafts kg/(m^2*s)
    real , dimension(np,nk) :: mfdq
    ! Flux difference of precipitation in updrafts kg/(m^2*s)
    real , dimension(np,nk) :: dmfup
    ! Flux difference of precipitation in downdrafts kg/(m^2*s)
    real , dimension(np,nk) :: dmfdp
    ! Flux of liquid water in updrafts kg/(m^2*s)
    real , dimension(np,nk) :: mful
    ! Updraft winds m/s
    real , dimension(np,nk) :: uu , vu
    ! Downdraft winds m/s
    real , dimension(np,nk) :: ud , vd
    ! Updraft kinetic energy m^2/s^2
    real , dimension(np,nk) :: kineu
    ! Downdraft kinetic energy m^2/s^2
    real , dimension(np,nk) :: kined
    ! Precipitation Flux kg/(m^2*s)
    real , dimension(np) :: rfl
    ! Mass Flux Updraft base of the cloud
    real , dimension(np) :: mfub , mfub1
    ! Change in precipitation fluxes due to melting kg/(m^2*s)
    real , dimension(np,nk) :: dpmel
    ! Precipitation flux
    real , dimension(np,nk) :: xrain
    ! Flux of frozen cloudwater in updrafts kg/(m^2*s)
    real , dimension(np,nk) :: lglac
    real , dimension(np) :: dqcv
    real , dimension(np) :: dhpbl
    real , dimension(np) :: wubase
    ! Entrainment , detrainment
    real , dimension(np,nk) :: dmfen , dmfde
    ! Flag
    integer , dimension(np,nk) :: ilab
    ! Level of max wind
    integer , dimension(np) :: ilwmin
    integer , dimension(np) :: idtop , ictop0
    ! Departure level for convection
    integer , dimension(np) :: idpl
    real , dimension(np) :: xcape , rheat
    logical , dimension(np) :: lddraf , llddraf3 , lldcum , llo2
    logical :: llo1
    integer :: ikb , itopm2 , k , ik , n
    real :: cons2 , cons , dh , dqmin , dz , eps , fac , &
                 mfmax , pbmpt , qumqe , xro , mfa , erate ,  &
                 derate , duten , dvten , tdis , xalv
    real , dimension(np) :: sfl
    real , dimension(np) :: tau ! adjustment time
    ! scaling factor for momentum and tracer massflux
    real , dimension(np) :: mfs , mfuub , mfuvb , xsum12 , xsum22
    real , dimension(np) :: mf_shal
    real , dimension(np,nk) :: mfuus , mfdus , mfudr , xtent , &
                                    mfddr , xtenu , xtenv , xtenq , &
                                    uv2
    logical :: llconscheck = .false.
    integer :: nt
    real , dimension(:,:) , allocatable :: xsumc
    real , dimension(:,:,:) , allocatable :: xtenc

    ! ---------------------------------------
    ! 0. Compute Saturation specific humidity
    ! ---------------------------------------
    ldcum(:) = .false.
    qs(:,:) = q(:,:)
    call satur(nk060,ph,t,qs)
    !------------------------------------
    ! 1. Specify constants and parameters
    ! -----------------------------------
    cons2 = rmfcfl/(egrav*dtc)
    cons = 1.0/(egrav*dtc)
    !---------------------------------------------
    ! 2. Initialize values at vertical grid points
    ! --------------------------------------------
    do k = 1, nk
     do n = n1, n2
      xtent(n,k) = tent(n,k)
      xtenq(n,k) = tenq(n,k)
      xtenu(n,k) = tenu(n,k)
      xtenv(n,k) = tenv(n,k)
     end do
    end do
!    do concurrent ( n = n1:n2, k = 1:nk )
!      xtent(n,k) = tent(n,k)
!      xtenq(n,k) = tenq(n,k)
!      xtenu(n,k) = tenu(n,k)
!      xtenv(n,k) = tenv(n,k)
!    end do
    call initcum
    !---------------------------
    ! 3. Cloud base calculations
    ! --------------------------
    ! ---------------------------------
    !   (A) Determine cloud base values
    ! ---------------------------------
    call cloudbase
    !-----------------------------------------------------------
    !   (B) Determine total moisture convergence and
    !       decide on type of cumulus convection on the basis of
    !       the depth of the convection
    !           deep    if cloud depth > 200mb
    !           shallow if cloud depth < 200mb
    ! ----------------------------------------------------------
    ! Calculate column and sub cloud layer moisture convergence
    ! and sub cloud layer moist static energy convergence
    do n = n1 , n2
      dqcv(n) = 0.0
      dhpbl(n) = 0.0
      idtop(n) = 0
    end do
    do k = nk060 , nk
      do n = n1 , n2
        dqcv(n) = dqcv(n) + max(0.0,tenq(n,k)) * (pf(n,k+1)-pf(n,k))
        if ( ldcum(n) .and. k >= kcbot(n) ) then
          dhpbl(n) = dhpbl(n) + &
            (wlhv*tenq(n,k)+cpd*tent(n,k))*(pf(n,k+1)-pf(n,k))
        end if
      end do
    end do
    !-----------------------------------------------------
    ! Estimate cloud height for entrainment/detrainment
    ! Calculations and initial determination of cloud type
    ! ----------------------------------------------------
    ! Specify initial cloud type
    !
    do n = n1 , n2
      if ( ldcum(n) ) then
        ikb = kcbot(n)
        itopm2 = ictop0(n)
        pbmpt = pf(n,ikb) - pf(n,itopm2)
        if ( pbmpt >= rdepths ) then
          ktype(n) = 1
        else
          ktype(n) = 2
        end if
      else
        ktype(n) = 0
      end if
    end do
    !-----------------------------------------------------------------------
    ! (C) calculate initial updraught mass flux and set lateral mixing rates
    !     for deep convection assume it is 10% of maximum value
    !     which is determined by the thickness of the layer and timestep
    !     for shallow convection calculated assuming a balance of moist
    !     static energy in the sub-cloud layer (ignores present of
    !     downdraughts)
    ! ----------------------------------------------------------------------
    if ( lmfwstar ) then
      do n = n1 , n2
        if ( ldcum(n) ) then
          ikb = kcbot(n)
          dz = max(0.0,min(1.5e3,(geof(n,ikb)-geof(n,nk+1))*regrav))
          mf_shal(n) = 0.07*(egrav/t(n,nk)*dz *      &
                       max(0.0,-ahfs(n,nk+1)*rcpd - &
                       ep1*t(n,nk)*qhfl(n,nk+1)))**.3333
          mfmax = (pf(n,ikb)-pf(n,ikb-1))*cons2*rmflic + rmflia
          mf_shal(n) = min(mf_shal(n),mfmax)
        end if
      end do
    end if
    do n = n1 , n2
      if ( ldcum(n) ) then
        ikb = kcbot(n)
        mfmax = (pf(n,ikb)-pf(n,ikb-1))*cons2*rmflic + rmflia
        !     deep convection
        if ( ktype(n) == 1 ) then
          mfub(n) = mfmax*0.1
        else if ( ktype(n) == 2 ) then
          !       shallow convection
          qumqe = qu(n,ikb) + lu(n,ikb) - qf(n,ikb)
          dqmin = max(0.01*qf(n,ikb),1.0e-10)
          dh = cpd*(tu(n,ikb)-tf(n,ikb)) + wlhv*qumqe
          dh = egrav*max(dh,1.e5*dqmin)
          if ( dhpbl(n) > 0.0 ) then
            mfub(n) = dhpbl(n)/dh
            mfub(n) = min(mfub(n),mfmax)
          else
            mfub(n) = mfmax*0.1
            ldcum(n) = .false.
          end if
          if ( lmfwstar ) mfub(n) = mf_shal(n)
        end if
      else
        ! No buoyancy cloud base from surface: set cloud base mass flux
        ! and mixing rate to default value for safety
        mfub(n) = 0.0
      end if
    end do
    !-----------------------------------------------
    ! 4. Determine cloud ascent for entraining plume
    ! ----------------------------------------------
    !  (B) Do ascent in absence of downdrafts
    ! --------------------------------------------
    call ascent
    !  (C) Check cloud depth and change entrainment rate accordingly
    !      Calculate precipitation rate (for downdraft calculation)
    ! -----------------------------------------------------------------------
    do n = n1 , n2
      if ( ldcum(n) ) then
        ikb = kcbot(n)
        itopm2 = kctop(n)
        pbmpt = pf(n,ikb) - pf(n,itopm2)
        if ( ktype(n) == 1 .and. pbmpt <  rdepths ) ktype(n) = 2
        if ( ktype(n) == 2 .and. pbmpt >= rdepths ) ktype(n) = 1
        ictop0(n) = kctop(n)
      end if
      rfl(n) = dmfup(n,1)
    end do
    do k = 2 , nk
      do n = n1 , n2
        rfl(n) = rfl(n) + dmfup(n,k)
      end do
    end do
    do concurrent ( n = n1:n2 , k = 1:nk )
      mfd(n,k) = 0.0
      mfds(n,k) = 0.0
      mfdq(n,k) = 0.0
      dmfdp(n,k) = 0.0
      dpmel(n,k) = 0.0
    end do
    !----------------------------------
    ! 5. Cumulus downdraft calculations
    ! ---------------------------------
    if ( lmfdd ) then
      !-------------------
      ! (A) Determine lfs
      ! --=---------------
      call lfs
      !---------------------------------------
      ! (B) Determine downdraft t,q and fluxes
      ! --------------------------------------
      call ddrafdsc
    end if
    !-----------
    ! 6. Closure
    ! ----------
    !   Recalculate cloud base massflux from a cape closure for deep
    !   convection (ktype=1) and by PBL equilibrum taking downdrafts
    !   into account for shallow convection (ktype=2)
    ! --------------------------------------------------------------
    ! Deep convection
    do n = n1 , n2
      rheat(n) = 0.0
      xcape(n) = 0.0
      mfub1(n) = mfub(n)
    end do
    do k = 1 , nk
      do n = n1 , n2
        llo1 = ldcum(n) .and. ktype(n) == 1
        if ( llo1 .and. k <= kcbot(n) .and. k > kctop(n) ) then
          ikb = kcbot(n)
          xro = pf(n,k)/(rgas*tf(n,k)*(1.0+ep1*qf(n,k)))
          dz = (geof(n,k-1)-geof(n,k))
          rheat(n) = rheat(n) + ((t(n,k-1)-t(n,k)+dz*rcpd) / &
                      tf(n,k)+ep1*(q(n,k-1)-q(n,k))) *       &
                      (egrav*(mfu(n,k)+mfd(n,k)))/xro
          xcape(n) = xcape(n) + ((tu(n,k)-tf(n,k))/tf(n,k) + &
                      ep1*(qu(n,k)-qf(n,k))-lu(n,k))*dz
        end if
      end do
    end do
    do n = n1 , n2
      if ( ldcum(n) .and. ktype(n) == 1 ) then
        ikb = kcbot(n)
        ik = kctop(n)
        xcape(n) = max(0.0,min(xcape(n),5000.0))
        rheat(n) = max(1.e-4,rheat(n))
        tau(n) = (geof(n,ik)-geof(n,ikb)) / &
                   ((2.0+min(15.0,wmean(n)))*egrav)*rtau
        tau(n) = max(dtc,min(10800.0,tau(n)))
        tau(n) = max(720.0,tau(n))
!        tau(n) = 8000.
        mfub1(n) = (xcape(n)*mfub(n))/(rheat(n)*tau(n))
        mfub1(n) = max(mfub1(n),0.001)
        mfmax = (pf(n,ikb)-pf(n,ikb-1))*cons2*rmflic + rmflia
        mfub1(n) = min(mfub1(n),mfmax)
      end if
    end do
    ! Shallow convection and mid_level
    do n = n1 , n2
      if ( ldcum(n) .and. (ktype(n) == 2 .or. ktype(n) == 3) ) then
        ikb = kcbot(n)
        if ( mfd(n,ikb) < 0.0 ) then
          eps = -mfd(n,ikb)/max(mfub(n),1.0e-10)
        else
          eps = 0.0
        end if
        qumqe = qu(n,ikb) + lu(n,ikb) - eps*qd(n,ikb) - (1.0-eps)*qf(n,ikb)
        dqmin = max(0.01*qf(n,ikb),1.0e-10)
        ! Maximum permisable value of ud base mass flux
        mfmax = (pf(n,ikb)-pf(n,ikb-1))*cons2*rmflic + rmflia
        ! Shallow convection
        if ( ktype(n) == 2 ) then
          dh = cpd*(tu(n,ikb)-eps*td(n,ikb) - &
                   (1.0-eps)*tf(n,ikb)) + wlhv*qumqe
          dh = egrav*max(dh,p00*dqmin)
          if ( dhpbl(n) > 0.0 ) then
            mfub1(n) = dhpbl(n)/dh
          else
            mfub1(n) = mfub(n)
          end if
          mfub1(n) = min(mfub1(n),mfmax)
          if ( lmfwstar ) mfub1(n) = mf_shal(n)
        end if
        ! Mid-level convection
        if ( ktype(n) == 3 ) then
          mfub1(n) = mfub(n)*(1.0+eps)
          mfub1(n) = min(mfub1(n),mfmax)
        end if
      end if
    end do
    ! Rescale DD fluxes if deep and shallow convection
    do k = 1 , nk
      do n = n1 , n2
        if ( lddraf(n) .and. (ktype(n) == 1 .or. ktype(n) == 2) ) then
          fac = mfub1(n)/max(mfub(n),1.0e-10)
          mfd(n,k) = mfd(n,k)*fac
          mfds(n,k) = mfds(n,k)*fac
          mfdq(n,k) = mfdq(n,k)*fac
          dmfdp(n,k) = dmfdp(n,k)*fac
          ! also rescale detrainment flux for ERA pp
          mfdde_rate(n,k) = mfdde_rate(n,k)*fac
        end if
      end do
    end do
    !--------------------------
    ! 6.1 Final closure=scaling
    ! -------------------------
    do n = n1 , n2
      if ( ldcum(n) ) mfs(n) = mfub1(n)/max(cmfcmin,mfub(n))
    end do
    do k = 2 , nk
      do n = n1 , n2
        if ( ldcum(n) .and. k >= kctop(n)-1 ) then
          ikb = kcbot(n)
          if ( k>ikb ) then
            dz = ((pf(n,nk+1)-pf(n,k))/(pf(n,nk+1)-pf(n,ikb)))
            mfu(n,k) = mfu(n,ikb)*dz
          end if
          mfmax = (pf(n,k)-pf(n,k-1))*cons2*rmflic + rmflia
          if ( mfu(n,k)*mfs(n) > mfmax ) then
            mfs(n) = min(mfs(n),mfmax/mfu(n,k))
          end if
        end if
      end do
    end do
    do k = 2 , nk
      do n = n1 , n2
        if ( ldcum(n) .and. k <= kcbot(n) .and. k >= kctop(n)-1 ) then
          mfu(n,k) = mfu(n,k)*mfs(n)
          mfus(n,k) = mfus(n,k)*mfs(n)
          mfuq(n,k) = mfuq(n,k)*mfs(n)
          mful(n,k) = mful(n,k)*mfs(n)
          dmfup(n,k) = dmfup(n,k)*mfs(n)
          dmfen(n,k) = dmfen(n,k)*mfs(n)
          lude(n,k) = lude(n,k)*mfs(n)
          mfude_rate(n,k) = mfude_rate(n,k)*mfs(n)
        end if
      end do
    end do
    !--------------------------------------------------------
    ! 6.2 In case that either deep or shallow is switched off
    !      reset ldcum to false-> fluxes set to zero
    ! -------------------------------------------------------
    ! exclude pathological ktype=2 kcbot=kctop=nk-1
    do n = n1 , n2
      if ( ktype(n) == 2 .and.        &
           kcbot(n) == kctop(n) .and. &
           kcbot(n) >= nk-1 ) then
        ldcum(n) = .false.
        ktype(n) = 0
      end if
    end do
    if ( .not. lmfscv .or. .not. lmfpen ) then
      do n = n1 , n2
        llo2(n) = .false.
        if ( (.not. lmfscv .and. ktype(n) == 2) .or. &
             (.not. lmfpen .and. ktype(n) == 1) ) then
          llo2(n) = .true.
          ldcum(n) = .false.
        end if
      end do
    end if
    !-------------------------------------
    ! 7. Determine final convective fluxes
    ! ------------------------------------
    !- set DD mass fluxes to zero above cloud top
    ! (because of inconsistency with second updraught)
    do n = n1 , n2
      if ( lddraf(n) .and. idtop(n) <= kctop(n) ) then
        idtop(n) = kctop(n) + 1
      end if
    end do
    do k = 2 , nk
      do n = n1 , n2
        if ( lddraf(n) ) then
          if ( k < idtop(n) ) then
            mfd(n,k) = 0.0
            mfds(n,k) = 0.0
            mfdq(n,k) = 0.0
            mfdde_rate(n,k) = 0.0
            dmfdp(n,k) = 0.0
          else if ( k == idtop(n) ) then
            mfdde_rate(n,k) = 0.0
          end if
        end if
      end do
    end do
    call cfluxes
    !- rescale DD fluxes if total mass flux becomes negative
    !- correct DD detrainment rates if entrainment becomes negative
    !- correct UD detrainment rates if entrainment becomes negative
    !- conservation correction for precip
    mfs(:) = 1.0
    do k = 2 , nk
      ! change for stability
      do n = n1 , n2
        if ( lddraf(n) .and. k >= idtop(n)-1 ) then
          mfmax = mfu(n,k)*0.98
          if ( mfd(n,k)+mfmax+1.e-15 < 0.0 ) then
            mfs(n) = min(mfs(n),-mfmax/mfd(n,k))
          end if
        end if
      end do
    end do
    mfuub(:) = 0.0
    do k = 2 , nk
      do n = n1 , n2
        if ( mfs(n) < 1.0 .and. k >= idtop(n)-1 ) then
          mfd(n,k) = mfd(n,k)*mfs(n)
          mfds(n,k) = mfds(n,k)*mfs(n)
          mfdq(n,k) = mfdq(n,k)*mfs(n)
          mfdde_rate(n,k) = mfdde_rate(n,k)*mfs(n)
          mfuub(n) = mfuub(n) - (1.0-mfs(n))*dmfdp(n,k)
          mflxr(n,k+1) = mflxr(n,k+1) + mfuub(n)
          dmfdp(n,k) = dmfdp(n,k)*mfs(n)
        end if
      end do
    end do
    do k = 2 , nk - 1
      do n = n1 , n2
        if ( lddraf(n) .and. k >= idtop(n)-1 ) then
          erate = -mfd(n,k) + mfd(n,k-1) + mfdde_rate(n,k)
          if ( erate < 0.0 ) then
            mfdde_rate(n,k) = mfdde_rate(n,k) - erate
          end if
        end if
        if ( ldcum(n) .and. k >= kctop(n)-1 ) then
          erate = mfu(n,k) - mfu(n,k+1) + mfude_rate(n,k)
          if ( erate < 0.0 ) then
            mfude_rate(n,k) = mfude_rate(n,k) - erate
          end if
          dmfup(n,k) = mflxr(n,k+1) + mflxs(n,k+1) - mflxr(n,k) - mflxs(n,k)
          dmfdp(n,k) = 0.0
        end if
      end do
    end do
    ! Avoid negative humidities at ddraught top
    do n = n1 , n2
      if ( lddraf(n) ) then
        k = idtop(n)
        ik = min(k+1,nk)
        if ( mfdq(n,k) < 0.3*mfdq(n,ik) ) then
          if ( abs(rmfsoltq) < almostzero ) then
            mfdq(n,k) = 0.3*mfdq(n,ik)
          else
            mfd(n,k) = 0.3*mfd(n,ik)
          end if
        end if
      end if
    end do
    ! Avoid negative humidities near cloud top because gradient of precip flux
    ! and detrainment / liquid water flux too large
    do k = 2 , nk
      do n = n1 , n2
        if ( ldcum(n) .and. k >= kctop(n)-1 .and. k < kcbot(n) ) then
          dz = dtc*egrav/(pf(n,k+1)-pf(n,k))
          mfa = mfuq(n,k+1) + mfdq(n,k+1) - mfuq(n,k) - mfdq(n,k) + &
                mful(n,k+1) - mful(n,k) + dmfup(n,k)
          mfa = (mfa-lude(n,k))*dz
          if ( q(n,k)+mfa < 0.0 ) then
            lude(n,k) = lude(n,k) + 2.0*(q(n,k)+mfa)/dz
          end if
          if ( lude(n,k) < 0.0 ) lude(n,k) = 0.0
        end if
        if ( .not. ldcum(n) ) mfude_rate(n,k) = 0.0
        if ( abs(mfd(n,k-1)) < almostzero ) mfdde_rate(n,k) = 0.0
      end do
    end do
    if ( llconscheck ) then
      if ( lmftrac .and. ntrac > 0 ) then
        allocate (xtenc(np,nk,ntrac))
        allocate (xsumc(np,4+ntrac))
        do nt = 1 , ntrac
          do k = 2 , nk
            do n = n1 , n2
              if ( ldcum(n) ) xtenc(n,k,nt) = tenc(n,k,nt)
            end do
          end do
        end do
      else
        allocate (xsumc(np,4))
      end if
    end if
    !---------------------------------
    ! 8. Update tendencies for t and q
    ! --------------------------------
    if ( rmfsoltq > 0.0 ) then
      !   derive draught properties for implicit
      do k = nk , 2 , -1
        do n = n1 , n2
          if ( ldcum(n) ) then
            if ( k > kcbot(n) ) then
              mfa = 1.0/max(1.e-15,mfu(n,k))
              qu(n,k) = qf(n,k) + mfuq(n,k)*mfa
              tu(n,k) = tf(n,k) + mfus(n,k)*mfa*rcpd
              mfus(n,k) = mfu(n,k)*(cpd*tu(n,k)+geof(n,k))
              mfuq(n,k) = mfu(n,k)*qu(n,k)
              if ( lddraf(n) ) then
                mfa = 1.0/min(-1.e-15,mfd(n,k))
                qd(n,k) = qf(n,k) + mfdq(n,k)*mfa
                td(n,k) = tf(n,k) + mfds(n,k)*mfa*rcpd
                mfdq(n,k) = mfd(n,k)*qd(n,k)
                mfds(n,k) = mfd(n,k)*(cpd*td(n,k)+geof(n,k))
              end if
            else if ( k <= kcbot(n) .and. k >= kctop(n) ) then
              mfus(n,k) = mfu(n,k)*(cpd*tu(n,k)+geof(n,k))
              mfuq(n,k) = mfu(n,k)*qu(n,k)
              mfds(n,k) = mfd(n,k)*(cpd*td(n,k)+geof(n,k))
              mfdq(n,k) = mfd(n,k)*qd(n,k)
            end if
          end if
        end do
      end do
    end if
    call dtdqc
    !-------------------------------------------------
    ! 9. Compute momentum in updraught and downdraught
    ! ------------------------------------------------
    if ( lmfdudv ) then
      do k = nk - 1 , 2 , -1
        ik = k + 1
        do n = n1 , n2
          if ( ldcum(n) ) then
            if ( k == kcbot(n) .and. ktype(n) < 3 ) then
              ikb = idpl(n)
              uu(n,k) = u(n,ikb-1)
              vu(n,k) = v(n,ikb-1)
            else if ( k == kcbot(n) .and. ktype(n) == 3 ) then
              uu(n,k) = u(n,k-1)
              vu(n,k) = v(n,k-1)
            end if
            if ( k < kcbot(n) .and. k >= kctop(n) ) then
              fac = 0.0
              if ( ktype(n) == 1 .or. ktype(n) == 3 ) fac = 2.0
              if ( ktype(n) == 1 .and. k <= kctop(n)+2 ) fac = 3.0
              erate = mfu(n,k) - mfu(n,ik) + (1.0+fac)*mfude_rate(n,k)
              derate = (1.0+fac)*mfude_rate(n,k)
              mfa = 1.0/max(cmfcmin,mfu(n,k))
              uu(n,k) = (uu(n,ik)*mfu(n,ik) + erate*u(n,k)-derate*uu(n,ik))*mfa
              vu(n,k) = (vu(n,ik)*mfu(n,ik) + erate*v(n,k)-derate*vu(n,ik))*mfa
            end if
          end if
        end do
      end do
      do k = 3 , nk
        ik = k - 1
        do n = n1 , n2
          if ( ldcum(n) ) then
            if ( k == idtop(n) ) then
              ud(n,k) = 0.5*(uu(n,k)+u(n,ik))
              vd(n,k) = 0.5*(vu(n,k)+v(n,ik))
            else if ( k > idtop(n) ) then
              erate = -mfd(n,k) + mfd(n,ik) + mfdde_rate(n,k)
              mfa = 1.0/min(-cmfcmin,mfd(n,k))
              ud(n,k) = (ud(n,ik)*mfd(n,ik) - &
                        erate*u(n,ik)+mfdde_rate(n,k)*ud(n,ik))*mfa
              vd(n,k) = (vd(n,ik)*mfd(n,ik) - &
                        erate*v(n,ik)+mfdde_rate(n,k)*vd(n,ik))*mfa
            end if
          end if
        end do
      end do
      !----------------------------------
      ! 9.1 Update tendencies for u and v
      ! ---------------------------------
      !---------------------------------------------------------------
      ! For explicit/semi-implicit rescale massfluxes for stability in
      ! momentum
      !---------------------------------------------------------------
      mfs(:) = 1.0
      if ( rmfsoluv <= 1.0 ) then
        do k = 2 , nk
          do n = n1 , n2
            if ( ldcum(n) .and. k >= kctop(n)-1 ) then
              mfmax = (pf(n,k)-pf(n,k-1))*cons
              if ( mfu(n,k) > mfmax .and. k >= kctop(n) ) then
                mfs(n) = min(mfs(n),mfmax/mfu(n,k))
              end if
            end if
          end do
        end do
      end if
      do k = 1 , nk
        do n = n1 , n2
          mfuus(n,k) = mfu(n,k)
          mfdus(n,k) = mfd(n,k)
          if ( ldcum(n) .and. k >= kctop(n)-1 ) then
            mfuus(n,k) = mfu(n,k)*mfs(n)
            mfdus(n,k) = mfd(n,k)*mfs(n)
          end if
        end do
      end do
      ! Recompute Draught properties below for Implicit
      ! based on linear flux profiles
      if ( rmfsoluv > 0.0 ) then
        do n = n1 , n2
          if ( ldcum(n) ) then
            k = kcbot(n)
            ik = k - 1
            mfuub(n) = mfuus(n,k)*(uu(n,k)-u(n,ik))
            mfuvb(n) = mfuus(n,k)*(vu(n,k)-v(n,ik))
          end if
        end do
        do k = 2 , nk
          ik = k - 1
          do n = n1 , n2
            if ( ldcum(n) .and. k > kcbot(n) ) then
              ikb = kcbot(n)
              dz = ((pf(n,nk+1)-pf(n,k)) / (pf(n,nk+1)-pf(n,ikb)))
              if ( ktype(n) == 3 ) dz = dz*dz
              mfa = 1.0/max(cmfcmin,mfuus(n,k))
              uu(n,k) = u(n,ik) + mfuub(n)*dz*mfa
              vu(n,k) = v(n,ik) + mfuvb(n)*dz*mfa
              mfdus(n,k) = mfdus(n,ikb)*dz
              ud(n,k) = u(n,ik) + ud(n,ikb) - u(n,ikb-1)
              vd(n,k) = v(n,ik) + vd(n,ikb) - v(n,ikb-1)
            end if
            ! add UV perturb to correct wind bias
            if ( ldcum(n) .and. k >= kctop(n) ) then
              uu(n,k) = uu(n,k) - ruvper*sign(1.0,uu(n,k))
              vu(n,k) = vu(n,k) - ruvper*sign(1.0,vu(n,k))
            end if
          end do
        end do
      end if
      !------------------------------------
      ! End
      ! Intermediate Solution for stability
      !------------------------------------
      call dudvx(mfuus,mfdus)
      if ( lmfuvdis ) then
        ! add KE dissipation
        do n = n1 , n2
          xsum12(n) = 0.0
          xsum22(n) = 0.0
        end do
        do k = 1 , nk
          do n = n1 , n2
            uv2(n,k) = 0.0
            if ( ldcum(n) .and. k >= kctop(n)-1 ) then
              dz = (pf(n,k+1)-pf(n,k))
              duten = tenu(n,k) - xtenu(n,k)
              dvten = tenv(n,k) - xtenv(n,k)
              uv2(n,k) = sqrt(duten**2+dvten**2)
              xsum22(n) = xsum22(n) + uv2(n,k)*dz
              xsum12(n) = xsum12(n) - (u(n,k)*duten+v(n,k)*dvten)*dz
            end if
          end do
        end do
        do k = 1 , nk
          do n = n1 , n2
            if ( ldcum(n) .and. k>=kctop(n)-1 ) then
              dz = (pf(n,k+1)-pf(n,k))
              tdis = rcpd*xsum12(n)*uv2(n,k)/max(1.e-15,xsum22(n))
              tent(n,k) = tent(n,k) + tdis
            end if
          end do
        end do
      end if
    end if
    !--------------------------------------------------------
    ! 10. In case that either deep or shallow is switched off
    !     need to set some variables a posteriori to zero
    !--------------------------------------------------------
    if ( .not. lmfscv .or. .not. lmfpen ) then
      do k = 2 , nk
        do n = n1 , n2
          if ( llo2(n) .and. k >= kctop(n)-1 ) then
            tu(n,k) = t(n,k)
            qu(n,k) = q(n,k)
            lu(n,k) = 0.0
            penth(n,k) = 0.0
            mfude_rate(n,k) = 0.0
            mfdde_rate(n,k) = 0.0
          end if
        end do
      end do
      do n = n1 , n2
        if ( llo2(n) ) then
          kctop(n) = nk - 1
          kcbot(n) = nk - 1
        end if
      end do
    end if
    !------------------------------
    ! 11. Chemical tracer transport
    ! -----------------------------
    if ( lmftrac .and. ntrac > 0 ) then
      ! transport switched off for mid-level convection
      do n = n1 , n2
        if ( ldcum(n) .and. ktype(n) /= 3 .and. kcbot(n)-kctop(n) >= 1 ) then
          lldcum(n) = .true.
          llddraf3(n) = lddraf(n)
        else
          lldcum(n) = .false.
          llddraf3(n) = .false.
        end if
      end do
      ! check and correct mass fluxes for CFL criterium
      mfs(:) = 1.0
      if ( rmfsolct <= 3.0 ) then
        do k = 2 , nk
          do n = n1 , n2
            if ( lldcum(n) .and. k >= kctop(n) ) then
              mfmax = (pf(n,k)-pf(n,k-1))*0.8*cons
              if ( mfu(n,k) > mfmax ) then
                mfs(n) = min(mfs(n),mfmax/mfu(n,k))
              end if
            end if
          end do
        end do
      end if
      do k = 1 , nk
        do n = n1 , n2
          if ( lldcum(n) .and. k >= kctop(n)-1 ) then
            mfuus(n,k) = mfu(n,k)*mfs(n)
            mfudr(n,k) = mfude_rate(n,k)*mfs(n)
          else
            mfuus(n,k) = 0.0
            mfudr(n,k) = 0.0
          end if
          if ( llddraf3(n) .and. k >= idtop(n)-1 ) then
            mfdus(n,k) = mfd(n,k)*mfs(n)
            mfddr(n,k) = mfdde_rate(n,k)*mfs(n)
          else
            mfdus(n,k) = 0.0
            mfddr(n,k) = 0.0
          end if
        end do
      end do
      if ( lmfsmooth ) then
        ! smoothing of mass fluxes (gradients) at top and bottom of draughts
        do k = 2 , nk - 1
          do n = n1 , n2
            if ( llddraf3(n) .and. mfdus(n,k) < 0.0 .and. &
                 abs(mfdus(n,k+1)) < almostzero ) then
              erate = min(0.0,mfdus(n,k)-0.5*mfdus(n,k-1))
              mfdus(n,k) = mfdus(n,k) - erate
              mfddr(n,k) = mfddr(n,k) - erate
              mfddr(n,k+1) = -mfdus(n,k)
            end if
            if ( lldcum(n) .and. k==kctop(n) ) then
              erate = max(0.0,mfuus(n,k)-0.5*mfuus(n,k+1))
              mfuus(n,k) = mfuus(n,k) - erate
              mfudr(n,k) = mfudr(n,k) + erate
              mfudr(n,k-1) = mfuus(n,k)
            end if
          end do
        end do
        do k = nk - 1 , 2 , -1
          do n = n1 , n2
            if ( lldcum(n) ) then
              if ( abs(mfudr(n,k)) < almostzero .and. &
                       mfudr(n,k-1) > 0.0 ) then
                mfudr(n,k) = 0.5*mfudr(n,k-1)
              end if
            end if
          end do
        end do
      end if
      call ctracer(lldcum,llddraf3,mfuus,mfdus,mfudr,mfddr)
    end if
    !----------------------------------------------------------
    ! 12. Put detrainment rates from mflx units in units mflx/m
    ! ---------------------------------------------------------
    do k = 2 , nk
      do n = n1 , n2
        if ( ldcum(n) ) then
          xro = egrav/(geof(n,k)-geof(n,k+1)) ! 1/dz
          mfude_rate(n,k) = mfude_rate(n,k)*xro
          mfdde_rate(n,k) = mfdde_rate(n,k)*xro
          if ( k < kctop(n) ) then
            lu(n,k) = 0.0
            tu(n,k) = t(n,k)
            qu(n,k) = q(n,k)
          end if
        end if
      end do
    end do

    if ( llconscheck ) then
      !--------------------------------------
      ! 13. Conservation check AND correction
      ! -------------------------------------
      do n = n1 , n2
        xsumc(n,:) = 0.0
      end do
      do k = nk , 2 , -1
        do n = n1 , n2
          if ( ldcum(n) .and. k >= kctop(n)-1 ) then
            dz = (pf(n,k+1)-pf(n,k))*regrav
            xsumc(n,1) = xsumc(n,1) + &
                         (tenq(n,k)-xtenq(n,k))*dz + lude(n,k)
            xalv = mlw(t(n,k))
            xsumc(n,2) = xsumc(n,2) + &
                         cpd*(tent(n,k)-xtent(n,k))*dz - xalv*lude(n,k)
            xsumc(n,3) = xsumc(n,3) + (tenu(n,k)-xtenu(n,k))*dz
            xsumc(n,4) = xsumc(n,4) + (tenv(n,k)-xtenv(n,k))*dz
          end if
        end do
      end do
      if ( lmftrac .and. ntrac > 0 ) then
        do nt = 1 , ntrac
          do k = nk , 2 , -1
            do n = n1 , n2
              if ( ldcum(n) .and. k >= kctop(n)-1 ) then
                dz = (pf(n,k+1)-pf(n,k))*regrav
                xsumc(n,4+nt) = xsumc(n,4+nt) + (tenc(n,k,nt)-xtenc(n,k,nt))*dz
              end if
            end do
          end do
        end do
      end if
      do n = n1 , n2
        if ( ldcum(n) ) then
          xalv = mlw(t(n,nk))
          sfl(n) = mflxr(n,nk+1) + mflxs(n,nk+1)
          write (61,'(i4,a9,2f15.8,i4,a9,f15.8,a10,2f15.8)')     &
            n , ' CONS q: ' , -xsumc(n,1)*xalv , sfl(n)*xalv ,   &
            ktype(n) , ' CONS h: ' , xsumc(n,2) , ' CONS uv: ' , &
            xsumc(n,3) , xsumc(n,4)
          if ( lmftrac .and. ntrac > 0 ) then
            write (61,*) ' Conserv Error Tracers 1-' , ntrac , ' :'
            do nt = 1 , ntrac
              write (61,'(i4,e12.4)') nt , xsumc(n,4+nt)
            end do
          end if
          ikb = kctop(n)
          dz = (pf(n,nk+1)-pf(n,ikb-1))*regrav
          xsumc(n,1) = (xsumc(n,1)+sfl(n))/dz
          xsumc(n,2) = (xsumc(n,2)-xalv*sfl(n))/(dz*cpd)
        end if
      end do
      deallocate (xsumc)
      if ( lmftrac .and. ntrac > 0 ) deallocate (xtenc)
    end if
    !-------------------------------------------------------
    ! 14. Compute convective tendencies for liquid and solid
    !     cloud condensate
    ! ------------------------------------------------------
    do k = 1 , nk
      do n = n1 , n2
        tenl(n,k) = lude(n,k)*egrav/(pf(n,k+1)-pf(n,k))
        teni(n,k) = (1.0-xalpha(t(n,k)))*tenl(n,k)
        tenl(n,k) = tenl(n,k) - teni(n,k)
!        mflxr(n,k) = mflxr(n,k)*1.e-3     ! cosi' non si devono molt. per 1.e3 e le unità corrispondono
!        mflxs(n,k) = mflxs(n,k)*1.e-3     ! come sopra
      end do
    end do
!    do n = n1 , n2
!      mflxr(n,nk+1) = mflxr(n,nk+1)*1.e-3 ! come sopra
!      mflxs(n,nk+1) = mflxs(n,nk+1)*1.e-3 ! come sopra
!    end do

    contains
    !
    ! This routine interpolates large-scale fields of t,q etc.
    ! to sigma levels (i.e. grid for massflux scheme), determines level
    ! of maximum vertical velocity and initializes values for updrafts
    ! and downdrafts interface
    !
    subroutine initcum
      implicit none
      real , dimension(np) :: wmax
      real , dimension(np) :: xph
      logical , dimension(np) :: llflag
      integer :: icall , ik , k , n , km1
      real :: zs
      !--------------------------------------------------
      ! 1. Specify large scale parameters at half levels
      !    adjust temperature fields if staticly unstable
      !    find level of maximum vertical velocity
      ! -------------------------------------------------
      do k = 2 , nk
        do n = n1 , n2
          tf(n,k) = (max(cpd*t(n,k-1) + &
            geo(n,k-1),cpd*t(n,k)+geo(n,k))-geof(n,k))*rcpd
          qf(n,k) = q(n,k-1)
          qsf(n,k) = qs(n,k-1)
          xph(n) = pf(n,k)
          llflag(n) = .true.
        end do
        if ( k >= nk-1 .or. k < nk060 ) cycle
        ik = k
        icall = 3
        call moistadj(ik,xph,tf,qsf,llflag,icall)
        do n = n1 , n2
          qf(n,k) = min(q(n,k-1),qs(n,k-1))+(qsf(n,k)-qs(n,k-1))
          qf(n,k) = max(qf(n,k),0.0)
        end do
      end do
      do n = n1 , n2
        tf(n,nk) = (cpd*t(n,nk)+geo(n,nk)-geof(n,nk))*rcpd
        qf(n,nk) = q(n,nk)
        tf(n,1) = t(n,1)
        qf(n,1) = q(n,1)
        ilwmin(n) = nk
        wmax(n) = 0.0
      end do
      do k = nk - 1 , 2 , -1
        do n = n1 , n2
          zs = max(cpd*tf(n,k)+geof(n,k),cpd*tf(n,k+1)+geof(n,k+1))
          tf(n,k) = (zs-geof(n,k))*rcpd
        end do
      end do
      do k = nk , 3 , -1
        do n = n1 , n2
          if ( omega(n,k) < wmax(n) ) then
            wmax(n) = omega(n,k)
            ilwmin(n) = k
          end if
        end do
      end do
      !-------------------------------------------------
      ! 2. Initialize values for updrafts and downdrafts
      ! ------------------------------------------------
      do k = 1 , nk
        do n = n1 , n2
          km1 = max(k-1,1)
          tu(n,k) = tf(n,k)
          td(n,k) = tf(n,k)
          qu(n,k) = qf(n,k)
          qd(n,k) = qf(n,k)
          lu(n,k) = 0.0
          uu(n,k) = u(n,km1)
          ud(n,k) = u(n,km1)
          vu(n,k) = v(n,km1)
          vd(n,k) = v(n,km1)
          ilab(n,k) = 0
          cvrainout(n,k) = 0.0
        end do
      end do
    end subroutine initcum
    !
    ! Solves bidiagonal system for implicit solution of advection equation
    ! interface. It returns updated value of quantity.
    !
    ! Numerical Recipes (Cambridge Press)
    ! Derived from tridiagonal algorihm with c=0, only one forward
    ! substitution necessary.
    !
    !          M  x  U  = R
    !          ELEMENTS OF MATRIX M ARE STORED IN VECTORS A, B, C
    !          (  B(ktop-1)     C(ktop-1)     0          0        )
    !          (  A(ktop)       B(ktop)       C(ktop)    0        )
    !          (  0             A(k)          B(k)       C(k)     )
    !          (  0             0             A(nk)      B(nk)    )
    !
    subroutine solver(ktop,wmask,a,b,r,u)
      implicit none
      integer , dimension(np) , intent(in) :: ktop ! cloud top
      logical , dimension(np,nk) , intent(in) :: wmask  ! mask
      real , dimension(np,nk) , intent(in) :: a    ! lower diagonal
      real , dimension(np,nk) , intent(in) :: b    ! diagonal
      real , dimension(np,nk) , intent(in) :: r    ! right hand side
      real , dimension(np,nk) , intent(out) :: u   ! solution
      integer :: k , n
      u(:,:) = 0.0
      do k = 2 , nk
        do n = n1 , n2
          if ( wmask(n,k) ) then
            if ( abs(b(n,k)) > almostzero ) then
              if ( k == ktop(n)-1 ) then
                u(n,k) = r(n,k)/b(n,k)
              else if ( k > ktop(n)-1 ) then
                u(n,k) = (r(n,k)-a(n,k)*u(n,k-1))/b(n,k)
              end if
            end if
          end if
        end do
      end do
    end subroutine solver
    !
    ! Computes specific humidity at saturation used by the diagnostic
    ! cloud scheme to compute relative humidity and liquid water content
    !
    subroutine satur(kt,pr,t,qsat)
      implicit none
      integer , intent(in) :: kt                    ! top level
      real , dimension(np,nk) , intent(in) :: pr    ! Pressure Pa
      real , dimension(np,nk) , intent(in) :: t     ! Temperature K
      real , dimension(np,nk) , intent(out) :: qsat ! Satur. specific humidity kg/kg
      integer :: k , n
      real :: qs
      do k = kt , nk
        do n = n1 , n2
          qs = min(qsmax,fesat(t(n,k))/pr(n,k))
          qsat(n,k) = qs/(1.0-ep1*qs)
        end do
      end do
    end subroutine satur
    !
    ! Produce adjusted t,q and l values
    !
    subroutine moistadj(kk,sp,t,q,ldflag,jcall)
      implicit none
      integer , intent(in) :: kk ! actual level
      real , dimension(np) , intent(in) :: sp ! Surface pressure Pa
      real , dimension(np,nk) , intent(inout) :: t
      real , dimension(np,nk) , intent(inout) :: q
      logical , dimension(np) , intent(in) :: ldflag ! Active convection flag
      integer , intent(in) :: jcall ! Calling method
      integer :: jl
      real :: cond , cond1 , cor , qs , rp
      real :: zl , zi , zf , za
      !---------------------------------------------------------
      ! 1. Calculate condensation and adjust t and q accordingly
      ! --------------------------------------------------------
      if ( jcall == 1 ) then
        do jl = n1 , n2
          if ( ldflag(jl) ) then
            rp = 1.0/sp(jl)
            zl = 1.0/(t(jl,kk)-c4les)
            zi = 1.0/(t(jl,kk)-c4ies)
            za = xalpha(t(jl,kk))
            qs = c2es*(za*exp(c3les*(t(jl,kk)-tzero)*zl) + &
                  (1.0-za)*exp(c3ies*(t(jl,kk)-tzero)*zi))
            qs = qs*rp
            qs = min(qsmax,qs)
            cor = 1.0 - ep1*qs
            zf = za*c5alvcp*zl**2 + (1.0-za)*c5alscp*zi**2
            cond = (q(jl,kk)*cor**2-qs*cor)/(cor**2+qs*zf)
            if ( cond > 0.0 ) then
              t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond
              q(jl,kk) = q(jl,kk) - cond
              zl = 1.0/(t(jl,kk)-c4les)
              zi = 1.0/(t(jl,kk)-c4ies)
              za = xalpha(t(jl,kk))
              qs = c2es*(za*exp(c3les*(t(jl,kk)-tzero)*zl) + &
                    (1.0-za)*exp(c3ies*(t(jl,kk)-tzero)*zi))
              qs = qs*rp
              qs = xmin(qsmax,qs)
              cor = 1.0 - ep1*qs
              zf = za*c5alvcp*zl**2 + (1.0-za)*c5alscp*zi**2
              cond1 = (q(jl,kk)*cor**2-qs*cor)/(cor**2+qs*zf)
              if ( abs(cond) < almostzero ) cond1 = 0.0
              t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
              q(jl,kk) = q(jl,kk) - cond1
            end if
          end if
        end do
      else if ( jcall == 2 ) then
        do jl = n1 , n2
          if ( ldflag(jl) ) then
            rp = 1.0/sp(jl)
            qs = fesat(t(jl,kk))*rp
            qs = min(qsmax,qs)
            cor = 1.0/(1.0-ep1*qs)
            qs = qs*cor
            cond = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
            cond = min(cond,0.0)
            t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond
            q(jl,kk) = q(jl,kk) - cond
            qs = fesat(t(jl,kk))*rp
            qs = min(qsmax,qs)
            cor = 1.0/(1.0-ep1*qs)
            qs = qs*cor
            cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
            if ( abs(cond) < almostzero ) cond1 = min(cond1,0.0)
            t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
            q(jl,kk) = q(jl,kk) - cond1
          end if
        end do
      else if ( jcall == 0 ) then
        do jl = n1 , n2
          rp = 1.0/sp(jl)
          qs = fesat(t(jl,kk))*rp
          qs = min(qsmax,qs)
          cor = 1.0/(1.0-ep1*qs)
          qs = qs*cor
          cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
          t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
          q(jl,kk) = q(jl,kk) - cond1
          qs = fesat(t(jl,kk))*rp
          qs = min(qsmax,qs)
          cor = 1.0/(1.0-ep1*qs)
          qs = qs*cor
          cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
          t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
          q(jl,kk) = q(jl,kk) - cond1
        end do
      else if ( jcall == 4 ) then
        do jl = n1 , n2
          if ( ldflag(jl) ) then
            rp = 1.0/sp(jl)
            qs = fesat(t(jl,kk))*rp
            qs = min(qsmax,qs)
            cor = 1.0/(1.0-ep1*qs)
            qs = qs*cor
            cond = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
            t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond
            q(jl,kk) = q(jl,kk) - cond
            qs = fesat(t(jl,kk))*rp
            qs = min(qsmax,qs)
            cor = 1.0/(1.0-ep1*qs)
            qs = qs*cor
            cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
            t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
            q(jl,kk) = q(jl,kk) - cond1
          end if
        end do
      else if ( jcall == 5 ) then ! Same as 4 but with LDFLAG all true
        do jl = n1 , n2
          rp = 1.0/sp(jl)
          qs = fesat(t(jl,kk))*rp
          qs = min(qsmax,qs)
          cor = 1.0/(1.0-ep1*qs)
          qs = qs*cor
          cond = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
          t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond
          q(jl,kk) = q(jl,kk) - cond
          qs = fesat(t(jl,kk))*rp
          qs = min(qsmax,qs)
          cor = 1.0/(1.0-ep1*qs)
          qs = qs*cor
          cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
          t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
          q(jl,kk) = q(jl,kk) - cond1
        end do
      else if ( jcall == 3 ) then
        do jl = n1 , n2
          rp = 1.0/sp(jl)
          qs = fesat(t(jl,kk))*rp
          qs = min(qsmax,qs)
          cor = 1.0/(1.0-ep1*qs)
          qs = qs*cor
          cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
          t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
          q(jl,kk) = q(jl,kk) - cond1
          qs = fesat(t(jl,kk))*rp
          qs = min(qsmax,qs)
          cor = 1.0/(1.0-ep1*qs)
          qs = qs*cor
          cond1 = (q(jl,kk)-qs)/(1.0+qs*cor*fdqsat(t(jl,kk)))
          t(jl,kk) = t(jl,kk) + mlwocp(t(jl,kk))*cond1
          q(jl,kk) = q(jl,kk) - cond1
        end do
      else
        stop 'Unknown method jcall in moistadj'
      end if

    end subroutine moistadj
    !
    ! This routine does the calculations for cloud ascents, i.e. produce
    ! cloud ascents vertical profiles of T,Q,L,U AND V and corresponding
    ! fluxes as well as precipitation rates.
    ! Lift surface air dry-adiabatically to cloud base and then calculate
    ! moist ascent for entraining/detraining plume.
    ! Entrainment and detrainment rates differ for shallow and deep cumulus
    ! convection. In case there is no penetrative or shallow convection
    ! check for possibility of mid level convection.
    !
    subroutine ascent
      implicit none
      real , dimension(np,nk) :: buo
      real , dimension(np) :: ndmfen , ndmfde , qold , luold , precip
      real , dimension(np) :: dpmean
      real , dimension(np) :: zoentr , xph
      logical , dimension(np) :: llflag , llflaguv , llo1
      logical :: llo3
      integer :: icall , ik , is , k , n , ikb
      integer :: nll , nlm
      integer , dimension(np) :: nlx
      real :: cldmax , cprc2 , cwifrac , alfaw , bc ,   &
                   be , buoc , zc , cbf , cons2 , zd , zdfi , dkbuo , &
                   dken , dnoprc , zdt , fac , facbuo , zint ,       &
                   kedke , lcrit , leen , lnew , mfmax , mftest ,     &
                   mfulk , mfun , mfuqk , mfusk , prcdgw , prcon ,    &
                   qeen , qude , rnew , rold , scde , seen , &
                   zvi , zvv , zvw , zwu , zco , arg , entrpen
      real :: change , zxs , zxe
      logical , dimension(np) :: llklab
      !----------------------
      ! 1. Specify parameters
      ! ---------------------
      cons2 = rmfcfl/(egrav*dtc)
      facbuo = 0.5/(1.0+0.5)
      cldmax = 5.e-3
      cwifrac = 0.5
      cprc2 = 0.5
      !----------------------
      ! 2. Set default values
      ! ---------------------
      llo3 = .false.
      do n = n1 , n2
        luold(n) = 0.0
        if ( .not. ldcum(n) ) then
          kcbot(n) = -1
          mfub(n) = 0.0
          qu(n,nk) = 0.0
          ktype(n) = 0
        end if
        wmean(n) = 0.0
        dpmean(n) = 0.0
        zoentr(n) = 0.0
      end do
      ! Initalize various quantities
      ! Note that liquid water and kinetic energy at cloud base is preserved
      do n = n1 , n2
        llklab(n) = .false.
        if ( .not. ldcum(n) .or. ktype(n) == 3 ) llklab(n) = .true.
      end do
      do k = 1 , nk
        do n = n1 , n2
          if ( k /= kcbot(n) ) lu(n,k) = 0.0
          kineu(n,k) = 0.0
        end do
        do n = n1 , n2
          mfu(n,k) = 0.0
          mfus(n,k) = 0.0
          mfuq(n,k) = 0.0
          mful(n,k) = 0.0
        end do
        do n = n1 , n2
          lude(n,k) = 0.0
          lglac(n,k) = 0.0
          dmfup(n,k) = 0.0
          xrain(n,k) = 0.0
        end do
        do n = n1 , n2
          buo(n,k) = 0.0
          if ( llklab(n) ) ilab(n,k) = 0
          if ( .not. ldcum(n) .and. ph(n,k) < 4.0e4 ) ictop0(n) = k
          dmfen(n,k) = 0.0
          mfude_rate(n,k) = 0.0
        end do
      end do
      do n = n1 , n2
        if ( ktype(n) == 3 ) ldcum(n) = .false.
      end do
      !-----------------------------------------
      ! 3. Initialize values at cloud base level
      ! ----------------------------------------
      do n = n1 , n2
        kctop(n) = kcbot(n)
        if ( ldcum(n) ) then
          ikb = kcbot(n)
          kineu(n,ikb) = 0.5*wubase(n)**2
          mfu(n,ikb) = mfub(n)
          mfus(n,ikb) = mfub(n)*(cpd*tu(n,ikb)+geof(n,ikb))
          mfuq(n,ikb) = mfub(n)*qu(n,ikb)
          mful(n,ikb) = mfub(n)*lu(n,ikb)
        end if
      end do
      !-------------------------------------------------------
      ! 4. Do ascent: subcloud layer (ilab=1) ,clouds (ilab=2)
      !    By doing first dry-adiabatic ascent and then
      !    by adjusting t,q and l accordingly, then check for
      !    buoyancy and set flags accordingly
      ! ------------------------------------------------------
      do k = nk - 1 , 3 , -1
        ! Specify cloud base values for midlevel convection
        ! in case there is not already convection
        ! ----------------------------------------------------
        ik = k
        call mcbase(ik)
        is = 0
        nlm = 0
        do n = n1 , n2
          llflag(n) = .false.
          precip(n) = 0.0
          llo1(n) = .false.
          is = is + ilab(n,k+1)
          if ( ilab(n,k+1) == 0 ) ilab(n,k) = 0
          if ( (ldcum(n) .and. ilab(n,k+1) == 2) .or.   &
               (ktype(n) == 3 .and. ilab(n,k+1) == 1) ) then
            llflag(n) = .true.
            nlm = nlm + 1
            nlx(nlm) = n
          end if
          if ( ilab(n,k+1) > 0 ) then
            llflaguv(n) = .true.
          else
            llflaguv(n) = .false.
          end if
          xph(n) = ph(n,k)
          if ( ktype(n) == 3 .and. k == kcbot(n) ) then
            mfmax = (pf(n,k)-pf(n,k-1))*cons2*rmflic + rmflia
            if ( mfub(n) > mfmax ) then
              fac = mfmax/mfub(n)
              mfu(n,k+1) = mfu(n,k+1)*fac
              mfus(n,k+1) = mfus(n,k+1)*fac
              mfuq(n,k+1) = mfuq(n,k+1)*fac
              mfub(n) = mfmax
            end if
          end if
        end do
        if ( is > 0 ) llo3 = .true.
        !--------------------------
        ! Specify entrainment rates
        ! -------------------------
        ik = k
        call entrainm(ik,llo3,ndmfen,ndmfde)
        !----------------------------------------------------
        ! Do adiabatic ascent for entraining/detraining plume
        ! ---------------------------------------------------
        if ( llo3 ) then
          do n = n1 , n2
            qold(n) = 0.0
          end do
          do nll = 1 , nlm
            n = nlx(nll)
            ndmfde(n) = min(ndmfde(n),0.75*mfu(n,k+1))
            if ( k == kcbot(n) ) then
              entrpen = merge(entrpen_lnd,entrpen_ocn,ldland(n))
              zoentr(n) = -entrpen*(min(1.0,q(n,k)/qs(n,k)) - &
                           1.0)*(geof(n,k)-geof(n,k+1))*regrav
              zoentr(n) = min(0.4,zoentr(n))*mfu(n,k+1)
            end if
            if ( k < kcbot(n) ) then
              mfmax = (pf(n,k)-pf(n,k-1))*cons2*rmflic + rmflia
              zxs = max(mfu(n,k+1)-mfmax,0.0)
              wmean(n) = wmean(n) + kineu(n,k+1)*(ph(n,k+1)-ph(n,k))
              dpmean(n) = dpmean(n) + ph(n,k+1) - ph(n,k)
              ndmfen(n) = zoentr(n)
              if ( ktype(n) >= 2 ) then
                ndmfen(n) = entshalp*ndmfen(n)
                ndmfde(n) = ndmfen(n)
              end if
              ndmfde(n) = ndmfde(n) * (1.6-min(1.0,q(n,k)/qs(n,k)))
              mftest = mfu(n,k+1) + ndmfen(n) - ndmfde(n)
              change = max(mftest-mfmax,0.0)
              zxe = max(change-zxs,0.0)
              ndmfen(n) = ndmfen(n) - zxe
              change = change - zxe
              ndmfde(n) = ndmfde(n) + change
            end if
            dmfen(n,k) = ndmfen(n) - ndmfde(n)
            mfu(n,k) = mfu(n,k+1) + ndmfen(n) - ndmfde(n)
            qeen = qf(n,k+1)*ndmfen(n)
            seen = (cpd*tf(n,k+1)+geof(n,k+1))*ndmfen(n)
            if ( qctot(n,k) > 1.0e-10 ) then
              leen = qctot(n,k)*ndmfen(n)
            else
              leen = 0.0
            end if
            scde = (cpd*tu(n,k+1)+geof(n,k+1))*ndmfde(n)
            qude = qu(n,k+1)*ndmfde(n)
            lude(n,k) = lu(n,k+1)*ndmfde(n)
            mfusk = mfus(n,k+1) + seen - scde
            mfuqk = mfuq(n,k+1) + qeen - qude
            mfulk = mful(n,k+1) + leen - lude(n,k)
            lu(n,k) = mfulk*(1.0/max(cmfcmin,mfu(n,k)))
            qu(n,k) = mfuqk*(1.0/max(cmfcmin,mfu(n,k)))
            tu(n,k) = (mfusk * &
              (1.0/max(cmfcmin,mfu(n,k)))-geof(n,k))*rcpd
            tu(n,k) = max(100.0,tu(n,k))
            tu(n,k) = min(400.0,tu(n,k))
            qold(n) = qu(n,k)
            xrain(n,k) = xrain(n,k+1)*(mfu(n,k+1)-ndmfde(n)) * &
                            (1.0/max(cmfcmin,mfu(n,k)))
            luold(n) = lu(n,k)
          end do
          ! reset to environmental values if below departure level
          do n = n1 , n2
            if ( k > idpl(n) ) then
              tu(n,k) = tf(n,k)
              qu(n,k) = qf(n,k)
              lu(n,k) = 0.0
              luold(n) = lu(n,k)
            end if
          end do
          ! Do corrections for moist ascent by adjusting t,q and l
          ! ------------------------------------------------------
          ik = k
          icall = 1
          if ( nlm > 0 ) then
            call moistadj(ik,xph,tu,qu,llflag,icall)
          end if
          do nll = 1 , nlm
            n = nlx(nll)
            if ( qu(n,k) /= qold(n) ) then
              lglac(n,k) = lu(n,k) * ((1.0-xalpha(tu(n,k)))- &
                                     (1.0-xalpha(tu(n,k+1))))
              tu(n,k) = tu(n,k) + wlhfocp*lglac(n,k)
            end if
          end do
          do nll = 1 , nlm
            n = nlx(nll)
            if ( qu(n,k) /= qold(n) ) then
              ilab(n,k) = 2
              lu(n,k) = lu(n,k) + qold(n) - qu(n,k)
              bc = tu(n,k)*(1.0+ep1*qu(n,k)-lu(n,k+1) - xrain(n,k+1))
              be = tf(n,k)*(1.0+ep1*qf(n,k))
              buo(n,k) = bc - be
              ! set flags in case of midlevel convection
              if ( ktype(n) == 3 .and. ilab(n,k+1) == 1 ) then
                if ( buo(n,k) > -0.5 ) then
                  ldcum(n) = .true.
                  kctop(n) = k
                  kineu(n,k) = 0.5
                else
                  ilab(n,k) = 0
                  mfu(n,k) = 0.0
                  lude(n,k) = 0.0
                  lu(n,k) = 0.0
                end if
              end if
              if ( ilab(n,k+1) == 2 ) then
                if ( buo(n,k) < 0.0 .and. ilab(n,k+1) == 2 ) then
                  tf(n,k) = 0.5*(t(n,k)+t(n,k-1))
                  qf(n,k) = 0.5*(q(n,k)+q(n,k-1))
                  buo(n,k) = bc - tf(n,k)*(1.0+ep1*qf(n,k))
                end if
                buoc = (buo(n,k) / (tf(n,k)*(1.0+ep1*qf(n,k)))+buo(n,k+1) / &
                                   (tf(n,k+1)*(1.0+ep1*qf(n,k+1))))*0.5
                dkbuo = (geof(n,k)-geof(n,k+1))*facbuo*buoc
                ! mixing and "pressure" gradient term in upper
                ! troposphere
                if ( ndmfen(n) > 0.0 ) then
                  dken = min(1.0,(1.0+cwdrag)*ndmfen(n) / &
                         max(cmfcmin,mfu(n,k+1)))
                else
                  dken = min(1.0,(1.0+cwdrag)*ndmfde(n) / &
                         max(cmfcmin,mfu(n,k+1)))
                end if
                kineu(n,k) = (kineu(n,k+1)*(1.0-dken)+dkbuo) / (1.0+dken)
                if ( buo(n,k) < 0.0 .and. ilab(n,k+1) == 2 ) then
                  kedke = kineu(n,k)/max(1.0e-10,kineu(n,k+1))
                  kedke = max(0.0,min(1.0,kedke))
                  mfun = sqrt(kedke)*mfu(n,k+1)
                  ndmfde(n) = max(ndmfde(n),mfu(n,k+1)-mfun)
                  lude(n,k) = lu(n,k+1)*ndmfde(n)
                  mfu(n,k) = mfu(n,k+1) + ndmfen(n) - ndmfde(n)
                end if
                if ( buo(n,k) >- 0.2 .and. ilab(n,k+1) == 2 ) then
                  ikb = kcbot(n)
                  entrpen = merge(entrpen_lnd,entrpen_ocn,ldland(n))
                  zoentr(n) = entrpen*(0.3-(min(1.0,q(n,k-1) /    &
                         qs(n,k-1))-1.0))*(geof(n,k-1)-geof(n,k)) * &
                         regrav*min(1.0,qs(n,k)/qs(n,ikb))**3
                  zoentr(n) = min(0.4,zoentr(n))*mfu(n,k)
                else
                  zoentr(n) = 0.0
                end if
               ! Erase values if below departure level
                if ( k > idpl(n) ) then
                  mfu(n,k) = mfu(n,k+1)
                  kineu(n,k) = 0.5
                end if
                if ( kineu(n,k) > 0.0 .and. mfu(n,k) > 0.0 ) then
                  kctop(n) = k
                  llo1(n) = .true.
                else
                  ilab(n,k) = 0
                  mfu(n,k) = 0.0
                  kineu(n,k) = 0.0
                  ndmfde(n) = mfu(n,k+1)
                  lude(n,k) = lu(n,k+1)*ndmfde(n)
                end if
                ! store detrainment rates for updraught
                if ( mfu(n,k+1) > 0.0 ) mfude_rate(n,k) = ndmfde(n)
              end if
            else if ( ktype(n) == 2 .and. qu(n,k) == qold(n) ) then
              ilab(n,k) = 0
              mfu(n,k) = 0.0
              kineu(n,k) = 0.0
              ndmfde(n) = mfu(n,k+1)
              lude(n,k) = lu(n,k+1)*ndmfde(n)
              mfude_rate(n,k) = ndmfde(n)
            end if
          end do
          ! Calculate precipitation rate by analytic integration
          ! of equation for l
          do n = n1 , n2
            if ( llo1(n) ) then
              if ( ccn_available ) then
                dnoprc = ccn(n,k)*(4.0/3.0)*mathpi * &
                         ((rcrit*1e-6)**3)*rhow
                if ( ldland(n) ) then
                  prcdgw = rprc_lnd*regrav
                else
                  prcdgw = rprc_ocn*regrav
                end if
              else
                if ( ldland(n) ) then
                  dnoprc = 5.e-4
                  prcdgw = rprc_lnd*regrav
                else
                  dnoprc = 3.e-4
                  prcdgw = rprc_ocn*regrav
                end if
              end if
              if ( lu(n,k) > dnoprc ) then
                zwu = min(15.0,sqrt(2.0*max(0.1,kineu(n,k+1))))
                prcon = prcdgw/(0.75*zwu)
                ! Parameters for bergeron-findeisen process (T < -5C)
                zdt = min(rtber-rtice,max(rtber-tu(n,k),0.0))
                cbf = 1.0 + cprc2*sqrt(zdt)
                zco = prcon*cbf
                lcrit = dnoprc/cbf
                zdfi = geof(n,k) - geof(n,k+1)
                zc = (lu(n,k)-luold(n))
                arg = (lu(n,k)/lcrit)**2
                if ( arg < 25.0 ) then
                  zd = zco*(1.0-exp(-arg))*zdfi
                else
                  zd = zco*zdfi
                end if
                zint = exp(-zd)
                lnew = luold(n)*zint + zc/zd*(1.0-zint)
                lnew = max(0.0,min(lu(n,k),lnew))
                lnew = min(cldmax,lnew)
                precip(n) = max(0.0,luold(n)+zc-lnew)
                dmfup(n,k) = precip(n)*mfu(n,k)
                xrain(n,k) = xrain(n,k) + precip(n)
                lu(n,k) = lnew
                cvrainout(n,k) = precip(n)
              end if
            end if
          end do
          do n = n1 , n2
            if ( llo1(n) ) then
              if ( xrain(n,k) > 0.0 ) then
                zvw = 21.18*xrain(n,k)**0.2
                zvi = cwifrac*zvw
                alfaw = xalpha(tu(n,k))
                zvv = alfaw*zvw + (1.0-alfaw)*zvi
                rold = xrain(n,k) - precip(n)
                zc = precip(n)
                zwu = min(15.0,sqrt(2.0*max(0.1,kineu(n,k))))
                zd = zvv/zwu
                zint = exp(-zd)
                rnew = rold*zint + zc/zd*(1.0-zint)
                rnew = max(0.0,min(xrain(n,k),rnew))
                xrain(n,k) = rnew
              end if
            end if
          end do
          do nll = 1 , nlm
            n = nlx(nll)
            mful(n,k) = lu(n,k)*mfu(n,k)
            mfus(n,k) = (cpd*tu(n,k)+geof(n,k))*mfu(n,k)
            mfuq(n,k) = qu(n,k)*mfu(n,k)
          end do
        end if
      end do
      !----------------------
      ! 5. Final calculations
      ! ---------------------
      do n = n1 , n2
        if ( kctop(n) == -1 ) ldcum(n) = .false.
        kcbot(n) = max(kcbot(n),kctop(n))
        if ( ldcum(n) ) then
          wmean(n) = max(1.e-2,wmean(n)/max(1.0,dpmean(n)))
          wmean(n) = sqrt(2.0*wmean(n))
        end if
      end do
    end subroutine ascent
    !
    ! This routine calculates entrainment/detrainment rates for updrafts
    ! in cumulus parameterization. Input are environmental values t,q etc
    ! and updraft values t,q etc. It returns entrainment/detrainment rates
    ! Turbulent entrainment is simulated by a constant multiplied by a
    ! vertical scaling function
    !
    subroutine entrainm(kk,ldwork,dmfen,dmfde)
      implicit none
      integer , intent(in) :: kk ! input level
      logical , intent(in) :: ldwork                 ! enable/disable
      real , dimension(np) , intent(out) :: dmfen    ! Entrainment
      real , dimension(np) , intent(out) :: dmfde    ! Detrainment
      integer :: n
      real :: mf , entrpen , detrpen
      !-----------------------------------------------
      ! 1. Calculate entrainment and detrainment rates
      ! ----------------------------------------------
      if ( ldwork ) then
        do n = n1 , n2
          dmfen(n) = 0.0
          dmfde(n) = 0.0
        end do
        do n = n1 , n2
          if ( ldcum(n) ) then
            if ( kk < kcbot(n) ) then
              mf = mfu(n,kk+1)*(geof(n,kk)-geof(n,kk+1))*regrav
              entrpen = merge(entrpen_lnd,entrpen_ocn,ldland(n))
              detrpen = merge(detrpen_lnd,detrpen_ocn,ldland(n))
              dmfen(n) = entrpen*mf
              dmfde(n) = detrpen*mf
            end if
          end if
        end do
      end if
    end subroutine entrainm
    !
    ! This routine calculates cloud base values for midlevel convection
    ! Input are environmental values t,q etc. It returns cloudbase values
    ! for midlevel convection
    !
    subroutine mcbase(kk)
      implicit none
      integer , intent(in) :: kk                     ! current level
      integer :: n
      !-----------------------------------------------
      ! 1. Calculate entrainment and detrainment rates
      ! ----------------------------------------------
      do n = n1 , n2
        if ( .not.ldcum(n) .and. ilab(n,kk+1) == 0 ) then
          if ( lmfmid .and. geo(n,kk) >  5000.0 .and. &
                            geo(n,kk) < 10000.0 .and. &
                            q(n,kk) > 0.80*qs(n,kk) ) then
            tu(n,kk+1) = (cpd*t(n,kk)+geo(n,kk)-geof(n,kk+1))*rcpd
            qu(n,kk+1) = q(n,kk)
            lu(n,kk+1) = 0.0
            mfub(n) = min(max(cmfcmin,-omega(n,kk)*regrav),cmfcmax)
            mfu(n,kk+1) = mfub(n)
            mfus(n,kk+1) = mfub(n)*(cpd*tu(n,kk+1)+geof(n,kk+1))
            mfuq(n,kk+1) = mfub(n)*qu(n,kk+1)
            mful(n,kk+1) = 0.0
            dmfup(n,kk+1) = 0.0
            xrain(n,kk+1) = 0.0
            kcbot(n) = kk
            ilab(n,kk+1) = 1
            ktype(n) = 3
          end if
        end if
      end do
    end subroutine mcbase
    !
    ! This routine calculates level of free sinking for cumulus downdrafts
    ! and specifies t,q,u and v values to produce lfs-values for cumulus
    ! downdrafts for massflux cumulus parameterization interface
    ! Check for negative buoyancy of air of equal parts of moist
    ! environmental air and cloud air.
    !
    subroutine lfs
      implicit none
      integer , dimension(np) :: ikhsmin
      real , dimension(np,nk) :: tenwb , qenwb
      real , dimension(np) :: cond , xph , hsmin
      logical , dimension(np) :: llo2
      integer :: icall , ik , ike , is , k , n
      real :: buo , hsk , mftop , qtest , ttest
      !-------------------------------------
      ! 1. Set default values for downdrafts
      ! ------------------------------------
      do n = n1 , n2
        lddraf(n) = .false.
        idtop(n) = nk + 1
        ikhsmin(n) = nk + 1
        hsmin(n) = 1.e8
      end do
      if ( lmfdd ) then
        !------------------------------------------------------------------
        ! 2. Determine level of free sinking:
        !    downdrafts shall start at model level of minimum of saturation
        !    moist static energy or below respectively for every point and
        !    proceed as follows:
        !      (1) Determine level of minimum of hs
        !      (2) Determine wet bulb environmental t and q
        !      (3) Do mixing with cumulus cloud air
        !      (4) Check for negative buoyancy
        !      (5) If buoyancy>0 repeat (2) to (4) for next
        !          level below
        ! The assumption is that air of downdrafts is mixture of 50% cloud
        ! air + 50% environmental air at wet bulb temperature (i.e. which
        ! became saturated due to evaporation of rain and cloud water)
        ! ----------------------------------------------------------------
        do k = 3 , nk - 2
          do n = n1 , n2
            hsk = cpd*t(n,k) + geo(n,k) + mlw(t(n,k))*qs(n,k)
            if ( hsk < hsmin(n) ) then
              hsmin(n) = hsk
              ikhsmin(n) = k
            end if
          end do
        end do
        ike = nk - 3
        do k = 3 , ike
          ! -----------------------------------------------
          ! 2.1 Calculate wet-bulb temperature and moisture
          !     for environmental air
          ! -----------------------------------------------
          is = 0
          do n = n1 , n2
            tenwb(n,k) = tf(n,k)
            qenwb(n,k) = qf(n,k)
            xph(n) = pf(n,k)
            llo2(n) = ldcum(n) .and.                     &
              rfl(n) > 0.0 .and. .not.lddraf(n) .and. &
              (k < kcbot(n) .and. k > kctop(n)) .and.    &
              k >= ikhsmin(n)
            if ( llo2(n) ) is = is + 1
          end do
          if ( is == 0 ) cycle
          ik = k
          icall = 2
          call moistadj(ik,xph,tenwb,qenwb,llo2,icall)
          !-----------------------------------------------
          ! 2.2 Do mixing of cumulus and environmental air
          !     and check for negative buoyancy.
          !     Then set values for downdraft at lfs.
          ! ----------------------------------------------
          do n = n1 , n2
            if ( llo2(n) ) then
              ttest = 0.5*(tu(n,k)+tenwb(n,k))
              qtest = 0.5*(qu(n,k)+qenwb(n,k))
              buo = ttest*(1.0+ep1*qtest) - tf(n,k)*(1.0+ep1*qf(n,k))
              cond(n) = qf(n,k) - qenwb(n,k)
              mftop = -rmfdeps*mfub(n)
              if ( buo < 0.0 .and. rfl(n) > 10.0*mftop*cond(n) ) then
                idtop(n) = k
                lddraf(n) = .true.
                td(n,k) = ttest
                qd(n,k) = qtest
                mfd(n,k) = mftop
                mfds(n,k) = mfd(n,k)*(cpd*td(n,k)+geof(n,k))
                mfdq(n,k) = mfd(n,k)*qd(n,k)
                dmfdp(n,k-1) = -0.5*mfd(n,k)*cond(n)
                rfl(n) = rfl(n) + dmfdp(n,k-1)
              end if
            end if
          end do
        end do
      end if
    end subroutine lfs
    !
    ! This routine calculates cumulus downdraft descent to produce the
    ! vertical profiles for cumulus downdrafts (i.e. t,q,u and v and fluxes)
    ! It calculates moist descent for entraining/detraining plume by
    !   A) Moving air dry-adiabatically to next level below and
    !   B) Correcting for evaporation to obtain saturated state.
    !
    subroutine ddrafdsc
      implicit none
      real , dimension(np) :: dmfen , xdmfde , cond , oentr , buoy
      real , dimension(np) :: xph
      logical , dimension(np) :: llo2
      integer :: icall , ik , is , itopde , k , n
      real :: buo , buoyz , buoyv , xdmfdp , dz , entr , mfdqk ,  &
                   mfdsk , qdde , qeen , rain , sdde , seen , zentr , &
                   facbuo , dkbuo , dken
      itopde = nk950
      facbuo = 0.5/(1.0+0.5)
      !-------------------------------------------------------
      ! 1. Calculate moist descent for cumulus downdraft by
      !      (A) Calculating entrainment/detrainment rates,
      !          including organized entrainment dependent on
      !          negative buoyancy and assuming
      !          linear decrease of massflux in PBL
      !      (B) Doing moist descent - evaporative cooling
      !          and moistening
      !      (C) Checking for negative buoyancy and
      !          specifying final t,q,u,v and downward fluxes
      ! -----------------------------------------------------
      do n = n1 , n2
        oentr(n) = 0.0
        buoy(n) = 0.0
        dmfen(n) = 0.0
        xdmfde(n) = 0.0
        dmfde(n,:) = 0.0
        mfdde_rate(n,:) = 0.0
        kined(n,:) = 0.0
      end do
      do k = 3 , nk
        is = 0
        do n = n1 , n2
          xph(n) = pf(n,k)
          llo2(n) = lddraf(n) .and. mfd(n,k-1) < 0.0
          if ( llo2(n) ) is = is + 1
        end do
        if ( is == 0 ) cycle
        do n = n1 , n2
          if ( llo2(n) ) then
            entr = entrdd*mfd(n,k-1)*(geof(n,k-1)-geof(n,k))*regrav
            dmfen(n) = entr
            xdmfde(n) = entr
          end if
        end do
        if ( k > itopde ) then
          do n = n1 , n2
            if ( llo2(n) ) then
              dmfen(n) = 0.0
              xdmfde(n) = mfd(n,itopde)*(pf(n,k)-pf(n,k-1)) / &
                (pf(n,nk+1)-pf(n,itopde))
            end if
          end do
        end if
        if ( k <= itopde ) then
          do n = n1 , n2
            if ( llo2(n) ) then
              dz = -(geof(n,k-1)-geof(n,k))*regrav
              zentr = oentr(n)*dz*mfd(n,k-1)
              dmfen(n) = dmfen(n) + zentr
              dmfen(n) = max(dmfen(n),0.3*mfd(n,k-1))
              dmfen(n) = max(dmfen(n), &
                -0.75*mfu(n,k)-(mfd(n,k-1)-xdmfde(n)))
              dmfen(n) = min(dmfen(n),0.0)
            end if
            dmfde(n,k) = dmfen(n) - xdmfde(n)
          end do
        end if
        do n = n1 , n2
          if ( llo2(n) ) then
            mfd(n,k) = mfd(n,k-1) + dmfen(n) - xdmfde(n)
            seen = (cpd*tf(n,k-1)+geof(n,k-1))*dmfen(n)
            qeen = qf(n,k-1)*dmfen(n)
            sdde = (cpd*td(n,k-1)+geof(n,k-1))*xdmfde(n)
            qdde = qd(n,k-1)*xdmfde(n)
            mfdsk = mfds(n,k-1) + seen - sdde
            mfdqk = mfdq(n,k-1) + qeen - qdde
            qd(n,k) = mfdqk*(1.0/min(-cmfcmin,mfd(n,k)))
            td(n,k) = (mfdsk*(1.0/min(-cmfcmin,mfd(n,k)))-geof(n,k))*rcpd
            td(n,k) = min(400.0,td(n,k))
            td(n,k) = max(100.0,td(n,k))
            cond(n) = qd(n,k)
          end if
        end do
        ik = k
        icall = 2
        call moistadj(ik,xph,td,qd,llo2,icall)
        do n = n1 , n2
          if ( llo2(n) ) then
            cond(n) = cond(n) - qd(n,k)
            buo = td(n,k)*(1.0+ep1*qd(n,k)) - tf(n,k)*(1.0+ep1*qf(n,k))
            if ( rfl(n) > 0.0 .and. mfu(n,k) > 0.0 ) then
              rain = rfl(n)/mfu(n,k)
              buo = buo - td(n,k)*rain
            end if
            if ( buo >= 0.0 .or. rfl(n)<=(mfd(n,k)*cond(n)) ) then
              mfd(n,k) = 0.0
              buo = 0.0
            end if
            mfds(n,k) = (cpd*td(n,k)+geof(n,k))*mfd(n,k)
            mfdq(n,k) = qd(n,k)*mfd(n,k)
            xdmfdp = -mfd(n,k)*cond(n)
            dmfdp(n,k-1) = xdmfdp
            rfl(n) = rfl(n) + xdmfdp
            ! Compute organized entrainment for use at next level
            buoyz = buo/tf(n,k)
            buoyv = buoyz
            buoyz = min(buoyz,0.0)
            dz = -(geo(n,k-1)-geo(n,k))
            buoy(n) = buoy(n) + buoyz*dz
            oentr(n) = egrav*buoyz*0.5/(1.0+buoy(n))
            ! Store downdraught detrainment rates
            mfdde_rate(n,k) = -xdmfde(n)
            ! Compute kinetic energy
            dkbuo = dz*buoyv*facbuo
            if ( dmfen(n) < 0.0 ) then
              dken = min(1.0,(1.0+cwdrag)*dmfen(n) / &
                     min(-cmfcmin,mfd(n,k-1)))
            else
              dken = min(1.0,(1.0+cwdrag)*xdmfde(n) / &
                     min(-cmfcmin,mfd(n,k-1)))
            end if
            kined(n,k) = max(0.0, &
              (kined(n,k-1)*(1.0-dken)+dkbuo)/(1.0+dken))
          end if
        end do
      end do
    end subroutine ddrafdsc
    !
    ! Updates t and q tendencies, precipitation rates, global diagnostics
    !
    subroutine dtdqc
      implicit none
      logical :: lltest
      integer :: k , ik , n
      real :: ximp , xalv , zp , gq , gs , gh , zs , zq
      real , dimension(np,nk) :: xmfus , xmfuq , xmfds , xmfdq
      real , dimension(:,:) , allocatable :: dtdt , dqdt , dp
      real , dimension(:,:) , allocatable :: bb , r1 , r2
      logical , dimension(:,:) , allocatable :: llcumbas
      !-----------------------------
      ! 1. Setup and initializations
      ! ----------------------------
      ximp = 1.0 - rmfsoltq
      allocate (dtdt(np,nk))
      allocate (dqdt(np,nk))
      allocate (dp(np,nk))
      do k = 1 , nk
        do n = n1 , n2
          penth(n,k) = 0.0
        end do
      end do
      ! Zero detrained liquid water if diagnostic cloud scheme to be used
      ! This means that detrained liquid water will be evaporated in the
      ! cloud environment and not fed directly into a cloud liquid water
      ! variable
      lltest = .not. lepcld
      if ( lltest ) then
        do k = 1 , nk
          do n = n1 , n2
            lude(n,k) = 0.0
          end do
        end do
      end if
      do k = 1 , nk
        do n = n1 , n2
          if ( ldcum(n) ) then
            dp(n,k) = egrav/(pf(n,k+1)-pf(n,k))
            xmfus(n,k) = mfus(n,k)
            xmfds(n,k) = mfds(n,k)
            xmfuq(n,k) = mfuq(n,k)
            xmfdq(n,k) = mfdq(n,k)
          end if
        end do
      end do
      if ( rmfsoltq > 0.0 ) then
        !-------------------------------------------
        ! 2. Recompute convective fluxes if implicit
        ! ------------------------------------------
        do k = itopm2 , nk
          ik = k - 1
          do n = n1 , n2
            if ( ldcum(n) .and. k >= kctop(n)-1 ) then
              ! Compute interpolating coefficients GS and GQ
              ! for half-level values
              gq = (qf(n,k)-q(n,ik))/qs(n,k)
              gh = cpd*t(n,k) + geo(n,k)
              gs = (cpd*(tf(n,k)-t(n,ik)) + geof(n,k)-geo(n,ik))/gh
              ! Half-level environmental values for ZS and ZQ
              zs = cpd*(ximp*t(n,ik)+gs*t(n,k)) + geo(n,ik) + gs*geo(n,k)
              zq = ximp*q(n,ik) + gq*qs(n,k)
              xmfus(n,k) = mfus(n,k) - mfu(n,k)*zs
              xmfuq(n,k) = mfuq(n,k) - mfu(n,k)*zq
              if ( lddraf(n) .and. k >= idtop(n) ) then
                xmfds(n,k) = mfds(n,k) - mfd(n,k)*zs
                xmfdq(n,k) = mfdq(n,k) - mfd(n,k)*zq
              end if
            end if
          end do
        end do
      end if
      !----------------------
      ! 3. Compute tendencies
      ! ---------------------
      do k = itopm2 , nk
        if ( k < nk ) then
          do n = n1 , n2
            if ( ldcum(n) ) then
              xalv = mlw(t(n,k))
              dtdt(n,k) = dp(n,k)*rcpd *                      &
                (xmfus(n,k+1)-xmfus(n,k)+xmfds(n,k+1) -       &
                 xmfds(n,k)+wlhf*lglac(n,k)-wlhf*dpmel(n,k) - &
                 xalv*(mful(n,k+1)-mful(n,k)-lude(n,k)-dmfup(n,k)))
              dqdt(n,k) = dp(n,k)*(xmfuq(n,k+1) -                &
                xmfuq(n,k)+xmfdq(n,k+1)-xmfdq(n,k)+mful(n,k+1) - &
                mful(n,k)-lude(n,k)-dmfup(n,k))
            end if
          end do
        else
          do n = n1 , n2
            if ( ldcum(n) ) then
              xalv = mlw(t(n,k))
              dtdt(n,k) = -dp(n,k)*rcpd *                &
                (xmfus(n,k)+xmfds(n,k)+wlhf*dpmel(n,k) - &
                 xalv*(mful(n,k)+dmfup(n,k)))
              dqdt(n,k) = -dp(n,k)*(xmfuq(n,k) + &
                xmfdq(n,k)+(mful(n,k)+dmfup(n,k)))
            end if
          end do
        end if
      end do
      if ( abs(rmfsoltq) < almostzero ) then
        !----------------------
        ! 3.1 Update tendencies
        ! ---------------------
        do k = itopm2 , nk
          do n = n1 , n2
            if ( ldcum(n) ) then
              tent(n,k) = tent(n,k) + dtdt(n,k)
              tenq(n,k) = tenq(n,k) + dqdt(n,k)
              penth(n,k) = dtdt(n,k)*cpd
            end if
          end do
        end do
      else
        !----------------------
        ! 3.2 Implicit solution
        ! ---------------------
        ! Fill bi-diagonal Matrix vectors A=k-1, B=k, C=k+1;
        ! DTDT and DQDT correspond to the RHS ("constants") of the equation
        ! The solution is in R1 and R2
        allocate (bb(np,nk))
        allocate (r1(np,nk))
        allocate (r2(np,nk))
        allocate (llcumbas(np,nk))
        llcumbas(:,:) = .false.
        bb(:,:) = 1.0
        xmfus(:,:) = 0.0
        ! Fill vectors A, B and RHS
        do k = itopm2 , nk
          ik = k + 1
          do n = n1 , n2
            llcumbas(n,k) = ldcum(n) .and. k >= kctop(n) - 1
            if ( llcumbas(n,k) ) then
              zp = rmfsoltq*dp(n,k)*dtc
              xmfus(n,k) = -zp*(mfu(n,k)+mfd(n,k))
              dtdt(n,k) = dtdt(n,k)*dtc + t(n,k)
              dqdt(n,k) = dqdt(n,k)*dtc + q(n,k)
              if ( k < nk ) then
                bb(n,k) = 1.0 + zp*(mfu(n,ik)+mfd(n,ik))
              else
                bb(n,k) = 1.0
              end if
            end if
          end do
        end do
        call solver(kctop,llcumbas,xmfus,bb,dtdt,r1)
        call solver(kctop,llcumbas,xmfus,bb,dqdt,r2)
        ! Compute tendencies
        do k = itopm2 , nk
          do n = n1 , n2
            if ( llcumbas(n,k) ) then
              tent(n,k) = tent(n,k) + (r1(n,k)-t(n,k))/dtc
              tenq(n,k) = tenq(n,k) + (r2(n,k)-q(n,k))/dtc
              penth(n,k) = (r1(n,k)-t(n,k))/dtc
            end if
          end do
        end do
        deallocate (llcumbas)
        deallocate (r2)
        deallocate (r1)
        deallocate (bb)
      end if
      deallocate (dp)
      deallocate (dqdt)
      deallocate (dtdt)
    end subroutine dtdqc
    !
    ! Updates u and v tendencies, with a global diagnostic of dissipation
    ! Explicit upstream and implicit solution of vertical advection depending
    ! on value of rmfsoluv:
    !       0 = Explicit
    !     0-1 = Semi-Implicit
    !     >=1 = Implicit
    !
    ! For explicit solution: only one single iteration
    ! For implicit solution: first implicit solver, then explicit solver
    ! to correct tendencies below cloud base
    !
    subroutine dudvx(mfu,mfd)
      implicit none
      real , dimension(np,nk) , intent(in) :: mfu   ! Mass Flux Updraft
      real , dimension(np,nk) , intent(in) :: mfd   ! Mass Flux Downdraft
      real , dimension(np,nk) :: uen , ven , mfuu , mfdu , mfuv , mfdv
      integer :: ik , ikb , k , n
      real :: zp , ximp
      real , dimension(:,:) , allocatable :: dudt , dvdt , dp
      real , dimension(:,:) , allocatable :: bb , r1 , r2
      logical , dimension(:,:) , allocatable :: llcumbas
      ximp = 1.0 - rmfsoluv
      allocate (dudt(np,nk))
      allocate (dvdt(np,nk))
      allocate (dp(np,nk))
      do k = 1 , nk
        do n = n1 , n2
          if ( ldcum(n) ) then
            uen(n,k) = u(n,k)
            ven(n,k) = v(n,k)
            dp(n,k) = egrav/(pf(n,k+1)-pf(n,k))
          end if
        end do
      end do
      !--------------------------------------------------
      ! 1. Calculate fluxes and update u and v tendencies
      ! -------------------------------------------------
      do k = itopm2 , nk
        ik = k - 1
        do n = n1 , n2
          if ( ldcum(n) ) then
            mfuu(n,k) = mfu(n,k) * (uu(n,k) - ximp*uen(n,ik))
            mfuv(n,k) = mfu(n,k) * (vu(n,k) - ximp*ven(n,ik))
            mfdu(n,k) = mfd(n,k) * (ud(n,k) - ximp*uen(n,ik))
            mfdv(n,k) = mfd(n,k) * (vd(n,k) - ximp*ven(n,ik))
          end if
        end do
      end do
      ! linear fluxes below cloud
      if ( abs(rmfsoluv) < almostzero ) then
        do k = itopm2 , nk
          do n = n1 , n2
            if ( ldcum(n) .and. k > kcbot(n) ) then
              ikb = kcbot(n)
              zp = ((pf(n,nk+1)-pf(n,k))/(pf(n,nk+1)-pf(n,ikb)))
              if ( ktype(n) == 3 ) zp = zp*zp
              mfuu(n,k) = mfuu(n,ikb)*zp
              mfuv(n,k) = mfuv(n,ikb)*zp
              mfdu(n,k) = mfdu(n,ikb)*zp
              mfdv(n,k) = mfdv(n,ikb)*zp
            end if
          end do
        end do
      end if
      ! ----------------------
      ! 1.2 Compute tendencies
      ! ----------------------
      do k = itopm2 , nk
        if ( k < nk ) then
          ik = k + 1
          do n = n1 , n2
            if ( ldcum(n) ) then
              dudt(n,k) = dp(n,k)*(mfuu(n,ik)-mfuu(n,k)+mfdu(n,ik)-mfdu(n,k))
              dvdt(n,k) = dp(n,k)*(mfuv(n,ik)-mfuv(n,k)+mfdv(n,ik)-mfdv(n,k))
            end if
          end do
        else
          do n = n1 , n2
            if ( ldcum(n) ) then
              dudt(n,k) = -dp(n,k)*(mfuu(n,k)+mfdu(n,k))
              dvdt(n,k) = -dp(n,k)*(mfuv(n,k)+mfdv(n,k))
            end if
          end do
        end if
      end do
      if ( abs(rmfsoluv) < almostzero ) then
        !----------------------
        ! 1.3 Update tendencies
        ! ---------------------
        do k = itopm2 , nk
          do n = n1 , n2
            if ( ldcum(n) ) then
              tenu(n,k) = tenu(n,k) + dudt(n,k)
              tenv(n,k) = tenv(n,k) + dvdt(n,k)
            end if
          end do
        end do
      else
        !------------------------------------------------------------------
        ! 1.4 Implicit solution
        ! Fill bi-diagonal Matrix vectors A=k-1, B=k; reuse A and B
        ! DUDT and DVDT correspond to the RHS ("constants") of the equation
        ! The solution is in R1 and R2
        ! -----------------------------------------------------------------
        allocate (bb(np,nk))
        allocate (r1(np,nk))
        allocate (r2(np,nk))
        allocate (llcumbas(np,nk))
        llcumbas(:,:) = .false.
        bb(:,:) = 1.0
        mfuu(:,:) = 0.0
        ! Fill vectors A, B and RHS
        do k = itopm2 , nk
          ik = k + 1
          do n = n1 , n2
            llcumbas(n,k) = ldcum(n) .and. k >= kctop(n) - 1
            if ( llcumbas(n,k) ) then
              zp = rmfsoluv*dp(n,k)*dtc
              mfuu(n,k) = -zp*(mfu(n,k)+mfd(n,k))
              dudt(n,k) = dudt(n,k)*dtc + uen(n,k)
              dvdt(n,k) = dvdt(n,k)*dtc + ven(n,k)
              if ( k < nk ) then
                bb(n,k) = 1.0 + zp*(mfu(n,ik)+mfd(n,ik))
              else
                bb(n,k) = 1.0
              end if
            end if
          end do
        end do
        call solver(kctop,llcumbas,mfuu,bb,dudt,r1)
        call solver(kctop,llcumbas,mfuu,bb,dvdt,r2)
        do k = itopm2 , nk
          do n = n1 , n2
            if ( llcumbas(n,k) ) then
              tenu(n,k) = tenu(n,k) + (r1(n,k)-uen(n,k))/dtc
              tenv(n,k) = tenv(n,k) + (r2(n,k)-ven(n,k))/dtc
            end if
          end do
        end do
        deallocate (llcumbas)
        deallocate (r2)
        deallocate (r1)
        deallocate (bb)
      end if
      deallocate (dp)
      deallocate (dvdt)
      deallocate (dudt)
    end subroutine dudvx
    !
    ! This routine does the final calculation of convective fluxes in the
    ! cloud layer and in the subcloud layer
    !
    subroutine cfluxes
      implicit none
      real , dimension(np) :: rhebc
      integer :: ik , ikb , k , n
      integer , dimension(np) :: idbas
      logical :: llddraf
      real :: alfaw , cons1 , cons1a , cons2 , denom , drfl , &
                   drfl1 , fac , pdr , pds , xrfl , xrfln , rmin ,  &
                   rnew , snmlt , zp , rcpecons , rcucov
      !-------------------
      ! 0. Setup constants
      ! ------------------
      cons1a = cpd/(wlhf*egrav*rtaumel)
      cons2 = rmfcfl/(egrav*dtc)
      !-------------------------------------
      ! 1. Determine final convective fluxes
      ! ------------------------------------
      do n = n1 , n2
        rain(n) = 0.0
        if ( .not.ldcum(n) .or. idtop(n) < kctop(n) ) lddraf(n) = .false.
        if ( .not.ldcum(n) ) ktype(n) = 0
        idbas(n) = nk
        if ( ldland(n) ) then
          rhebc(n) = rhebc_lnd
        else
          rhebc(n) = rhebc_ocn
        end if
      end do
      ! To get identical results force itopm2 to 2
      itopm2 = 2
      do k = itopm2 , nk
        ikb = min(k+1,nk)
        do n = n1 , n2
          mflxr(n,k) = 0.0
          mflxs(n,k) = 0.0
          dpmel(n,k) = 0.0
          if ( ldcum(n) .and. k >= kctop(n) ) then
            mfus(n,k) = mfus(n,k) - mfu(n,k)*(cpd*tf(n,k)+geof(n,k))
            mfuq(n,k) = mfuq(n,k) - mfu(n,k)*qf(n,k)
            lglac(n,k) = mfu(n,k)*lglac(n,k)
            llddraf = lddraf(n) .and. k >= idtop(n)
            if ( llddraf ) then
              mfds(n,k) = mfds(n,k) - mfd(n,k)*(cpd*tf(n,k)+geof(n,k))
              mfdq(n,k) = mfdq(n,k) - mfd(n,k)*qf(n,k)
            else
              mfd(n,k) = 0.0
              mfds(n,k) = 0.0
              mfdq(n,k) = 0.0
              dmfdp(n,k-1) = 0.0
            end if
            if ( llddraf .and.           &
                 mfd(n,k) < 0.0 .and. &
                 abs(mfd(n,ikb)) < almostzero ) then
              idbas(n) = k
            end if
          else
            mfu(n,k) = 0.0
            mfd(n,k) = 0.0
            mfus(n,k) = 0.0
            mfds(n,k) = 0.0
            mfuq(n,k) = 0.0
            mfdq(n,k) = 0.0
            mful(n,k) = 0.0
            lglac(n,k) = 0.0
            dmfup(n,k-1) = 0.0
            dmfdp(n,k-1) = 0.0
            lude(n,k-1) = 0.0
          end if
        end do
      end do
      mflxr(:,nk+1) = 0.0
      mflxs(:,nk+1) = 0.0
      !----------------------------------
      ! 1.1 Scale fluxes below cloud base
      !      linear dcrease
      ! ---------------------------------
      do n = n1 , n2
        if ( ldcum(n) ) then
          ikb = kcbot(n)
          ik = ikb + 1
          zp = ((pf(n,nk+1)-pf(n,ik))/(pf(n,nk+1)-pf(n,ikb)))
          if ( ktype(n) == 3 ) zp = zp*zp
          mfu(n,ik) = mfu(n,ikb)*zp
          mfus(n,ik) = (mfus(n,ikb) - mlw(tf(n,ikb)) * mful(n,ikb))*zp
          mfuq(n,ik) = (mfuq(n,ikb)+mful(n,ikb))*zp
          mful(n,ik) = 0.0
        end if
      end do
      do k = itopm2 , nk
        do n = n1 , n2
          if ( ldcum(n) .and. k > kcbot(n)+1 ) then
            ikb = kcbot(n) + 1
            zp = ((pf(n,nk+1)-pf(n,k))/(pf(n,nk+1)-pf(n,ikb)))
            if ( ktype(n) == 3 ) zp = zp*zp
            mfu(n,k) = mfu(n,ikb)*zp
            mfus(n,k) = mfus(n,ikb)*zp
            mfuq(n,k) = mfuq(n,ikb)*zp
            mful(n,k) = 0.0
          end if
          ik = idbas(n)
          llddraf = lddraf(n) .and. k > ik .and. ik < nk
          if ( llddraf .and. ik == kcbot(n)+1 ) then
            zp = ((pf(n,nk+1)-pf(n,k))/(pf(n,nk+1)-pf(n,ik)))
            if ( ktype(n) == 3 ) zp = zp*zp
            mfd(n,k) = mfd(n,ik)*zp
            mfds(n,k) = mfds(n,ik)*zp
            mfdq(n,k) = mfdq(n,ik)*zp
            mfdde_rate(n,k) = -(mfd(n,k-1)-mfd(n,k))
          else if ( llddraf .and. ik /= kcbot(n)+1 .and. k == ik+1 ) then
            mfdde_rate(n,k) = -(mfd(n,k-1)-mfd(n,k))
          end if
        end do
      end do
      !-----------------------------------
      ! 2. Calculate rain/snow fall rates
      !    Calculate melting of snow
      !    Calculate evaporation of precip
      ! ----------------------------------
      do k = itopm2 , nk
        do n = n1 , n2
          if ( ldcum(n) .and. k >= kctop(n)-1 ) then
            rain(n) = rain(n) + dmfup(n,k)
            if ( mflxs(n,k) > 0.0 .and. t(n,k) > tzero ) then
              cons1 = cons1a*(1.0+0.5*(t(n,k)-tzero))
              fac = cons1*(pf(n,k+1)-pf(n,k))
              snmlt = min(mflxs(n,k),fac*(t(n,k)-tzero))
              dpmel(n,k) = snmlt
              qs(n,k) = fesat(t(n,k)-snmlt/fac)/ph(n,k)
            end if
            alfaw = xalpha(t(n,k))
            ! no liquid precipitation above melting level
            if ( t(n,k) < tzero .and. alfaw > 0.0 ) then
              lglac(n,k) = lglac(n,k)+alfaw*(dmfup(n,k)+dmfdp(n,k))
              alfaw = 0.0
            end if
            mflxr(n,k+1) = mflxr(n,k) + alfaw*(dmfup(n,k)+dmfdp(n,k))+dpmel(n,k)
            mflxs(n,k+1) = mflxs(n,k) + &
                      (1.0-alfaw)*(dmfup(n,k)+dmfdp(n,k)) - dpmel(n,k)
            if ( mflxr(n,k+1)+mflxs(n,k+1) < 0.0 ) then
              dmfdp(n,k) = -(mflxr(n,k)+mflxs(n,k)+dmfup(n,k))
              mflxr(n,k+1) = 0.0
              mflxs(n,k+1) = 0.0
              dpmel(n,k) = 0.0
            else if ( mflxr(n,k+1) < 0.0 ) then
              mflxs(n,k+1) = mflxs(n,k+1) + mflxr(n,k+1)
              mflxr(n,k+1) = 0.0
            else if ( mflxs(n,k+1) < 0.0 ) then
              mflxr(n,k+1) = mflxr(n,k+1) + mflxs(n,k+1)
              mflxs(n,k+1) = 0.0
            end if
          end if
        end do
      end do
      do k = itopm2 , nk
        do n = n1 , n2
          if ( ldcum(n) .and. k >= kcbot(n) ) then
            xrfl = mflxr(n,k) + mflxs(n,k)
            if ( xrfl > almostzero ) then
              rcpecons = merge(rcpec_lnd,rcpec_ocn,ldland(n))
              rcucov = merge(rcuc_lnd,rcuc_ocn,ldland(n))
              drfl1 = rcpecons * max(0.0,qs(n,k)-q(n,k))*rcucov * &
                      (sqrt(pf(n,k)/pf(n,nk+1)) / &
                      5.09e-3*xrfl/rcucov)**0.5777*(pf(n,k+1)-pf(n,k))
              rnew = xrfl - drfl1
              rmin = xrfl - rcucov*max(0.0,rhebc(n)*qs(n,k) - &
                      q(n,k))*cons2*(pf(n,k+1)-pf(n,k))
              rnew = max(rnew,rmin)
              xrfln = max(rnew,0.0)
              drfl = min(0.0,xrfln-xrfl)
              alfaw = xalpha(t(n,k))
              if ( t(n,k) < tzero ) alfaw = 0.0
              pdr = alfaw*dmfdp(n,k)
              pds = (1.0-alfaw)*dmfdp(n,k)
              denom = 1.0/max(almostzero,mflxr(n,k)+mflxs(n,k))
              mflxr(n,k+1) = mflxr(n,k) + pdr + dpmel(n,k) + &
                             drfl*mflxr(n,k)*denom
              mflxs(n,k+1) = mflxs(n,k) + pds - dpmel(n,k) + &
                             drfl*mflxs(n,k)*denom
              dmfup(n,k) = dmfup(n,k) + drfl
              if ( mflxr(n,k+1)+mflxs(n,k+1) < 0.0 ) then
                dmfup(n,k) = dmfup(n,k)-(mflxr(n,k+1)+mflxs(n,k+1))
                mflxr(n,k+1) = 0.0
                mflxs(n,k+1) = 0.0
                dpmel(n,k) = 0.0
              else if ( mflxr(n,k+1) < 0.0 ) then
                mflxs(n,k+1) = mflxs(n,k+1) + mflxr(n,k+1)
                mflxr(n,k+1) = 0.0
              else if ( mflxs(n,k+1) < 0.0 ) then
                mflxr(n,k+1) = mflxr(n,k+1) + mflxs(n,k+1)
                mflxs(n,k+1) = 0.0
              end if
            else
              mflxr(n,k+1) = 0.0
              mflxs(n,k+1) = 0.0
              dmfdp(n,k) = 0.0
              dpmel(n,k) = 0.0
            end if
          end if
        end do
      end do
    end subroutine cfluxes
    !
    ! This routine calculates cloud base fields, cloud base height and cloud
    ! top height. Produce cloud base and cloud top values for parametrization
    ! It returns cloud fields values and flags as follows:
    !    ilab = 0 for stable layers
    !    ilab = 1 for subcloud levels
    !    ilab = 2 for cloud levels level
    ! Include cycling over levels to find unstable departure/base level+
    ! mixed layer properties +w Trigger
    ! Lift surface air dry-adiabatically to cloud top
    ! (entraining plume, with entrainment proportional to (1/z))
    !
    subroutine cloudbase
      implicit none
      integer , dimension(np) :: ictop , icbot , ibotsc , iidpl
      integer , dimension(np,nk) :: iilab
      logical , dimension(np) :: ll_ldbase , llgo_on , lldeep , lldcum , &
                lldsc , llfirst , llresetn
      logical :: llreset
      integer :: icall , ik , is , k , n , kk , kt1 , kt2 , kt , kb
      real , dimension(np,nk) :: xs , suh , wu2h , buoh
      real , dimension(np,nk+1) :: xsenh , xqenh
      real , dimension(np) :: qold , xph
      real , dimension(np) :: zmix
      real , dimension(np) :: dz , cbase
      real , dimension(np,nk) :: xlu , xqu , xtu , xuu , xvu
      ! local for CAPE at every departure level
      real , dimension(np,nk) :: xcape
      real :: buof , c2 , epsadd
      real :: rho    ! Density at surface (kg/m^3)
      real :: khvfl  ! Surface buoyancy flux (K m/s)
      real :: ws     ! Sigma_w at lowest model level (m/s)
      real :: qexc   ! Humidity excess at lowest model level (kg/kg)
      real :: texc   ! Temperature excess at lowest model level (K)
      real :: eps    ! Fractional entrainment rate [m^-1]
      real :: tvenh  ! Environment virtual temperature (K)
      real :: tvuh   ! Updraft virtual temperature (K)
      real :: xlglac ! Updraft liquid water frozen in one layer
      real :: qsu , cor , dq , alfaw , facw , faci , fac ,     &
                   esdp , dqsdt , dtdp , dp , pdifftop , pdiffbot , &
                   sf , xqf , xaw , xbw
      real , dimension(np) :: tven1 , tvu1
      real :: tven2 , tvu2 ! pseudoadiabatic T_v
      real , dimension(np) :: dtvtrig ! virtual temperatures
      real :: work1 , work2 ! work for T and w perturbations
      real :: xtmp , entrpen
      !-----------------------------------
      ! 0. Initialize constants and fields
      ! ----------------------------------
      c2 = 0.55
      xaw = 1.0
      xbw = 1.0
      epsadd = 1.e-4
      do n = n1 , n2
        wubase(n) = 0.0
        llgo_on(n) = .true.
        llfirst(n) = .true.
        idpl(n) = nk
      end do
      kt1 = nk350
      kt2 = nk060
      do k = 1, nk
       do n = n1, n2
        xtu(n,k) = tu(n,k)
        xqu(n,k) = qu(n,k)
        xlu(n,k) = lu(n,k)
        xuu(n,k) = uu(n,k)
        xvu(n,k) = vu(n,k)
        iilab(n,k) = ilab(n,k)
        xcape(n,k) = 0.0
       end do
      end do
!      do concurrent ( n = n1:n2, k = 1:nk )
!        xtu(n,k) = tu(n,k)
!        xqu(n,k) = qu(n,k)
!        xlu(n,k) = lu(n,k)
!        xuu(n,k) = uu(n,k)
!        xvu(n,k) = vu(n,k)
!        iilab(n,k) = ilab(n,k)
!        xcape(n,k) = 0.0
!      end do
      !-------------------------------------------
      ! 1. Prepare fields by linear interpolation
      !    of specific humidity and static energy
      ! ------------------------------------------
      do k = 1, nk
       do n = n1, n2
        wu2h(n,k) = 0.0
        xs(n,k) = cpd*t(n,k) + geo(n,k)
        xqenh(n,k) = qf(n,k)        ! notare che xqenh e xsenh hanno dim. nk+1
        xsenh(n,k) = cpd*tf(n,k) + geof(n,k)
       end do
      end do
!      do concurrent ( n = n1:n2, k = 1:nk )
!        wu2h(n,k) = 0.0
!        xs(n,k) = cpd*t(n,k) + geo(n,k)
!        xqenh(n,k) = qf(n,k)
!        xsenh(n,k) = cpd*tf(n,k) + geof(n,k)
!      end do
      do kk = nk , kt1 , -1
        !
        ! Find first departure level that produces deepest cloud top
        ! or take surface level for shallow convection and Sc
        !
        ! ----------------------------------------------
        ! 1.2 Initialise fields at departure model level
        ! ----------------------------------------------
        !
        is = 0
        do n = n1 , n2
          if ( llgo_on(n) ) then
            is = is + 1
            iidpl(n) = kk   ! departure level
            icbot(n) = kk   ! cloud base level for convection,
                            ! (-1 if not found)
            ibotsc(n) = nk - 1
                            ! sc    base level for sc-clouds,
                            ! (-1 if not found)
            ictop(n) = nk - 1
                            ! cloud top for convection (-1 if not found)
            lldcum(n) = .false.
                            ! on exit: true if cloudbase=found
            lldsc(n) = .false.
                            ! on exit: true if cloudbase=found
            ll_ldbase(n) = .false.
                            ! on exit: true if cloudbase=found
            dtvtrig(n) = 0.0
            xuu(n,kk) = u(n,kk)*(pf(n,kk+1)-pf(n,kk))
            xvu(n,kk) = v(n,kk)*(pf(n,kk+1)-pf(n,kk))
          end if
        end do
        if ( is /= 0 ) then
          if ( kk == nk ) then
            do n = n1 , n2
              if ( llgo_on(n) ) then
                rho = pf(n,kk+1)/(rgas*(t(n,kk) * (1.0+ep1*q(n,kk))))
                khvfl = (ahfs(n,kk+1)*rcpd + ep1*t(n,kk)*qhfl(n,kk+1))/rho
                ws = 0.001 - 1.5*rkap*khvfl * &
                         (geof(n,nk)-geof(n,nk+1))/t(n,nk)
                if ( khvfl < 0.0 ) then
                  ws = 1.2*ws**.3333
                  iilab(n,kk) = 1
                  texc = max(-1.5*ahfs(n,kk+1)/(rho*ws*cpd),0.0)
                  qexc = max(-1.5*qhfl(n,kk+1)/(rho*ws),0.0)
                  xqu(n,kk) = xqenh(n,kk) + qexc
                  suh(n,kk) = xsenh(n,kk) + cpd*texc
                  xtu(n,kk) = (xsenh(n,kk)-geof(n,kk))*rcpd + texc
                  xlu(n,kk) = 0.0
                  wu2h(n,kk) = ws**2
                  !
                  ! Determine buoyancy at lowest half level
                  !
                  tvenh = (1.0+ep1*xqenh(n,kk)) * &
                           (xsenh(n,kk)-geof(n,kk))*rcpd
                  tvuh = (1.0+ep1*xqu(n,kk))*xtu(n,kk)
                  buoh(n,kk) = (tvuh-tvenh)*egrav/tvenh
                else
                  llgo_on(n) = .false. ! Non-convective point
                end if
              end if
            end do
          else
            do n = n1 , n2
              if ( llgo_on(n) ) then
                rho = pf(n,kk+1) / (rgas*(t(n,kk)*(1.0+ep1*q(n,kk))))
                iilab(n,kk) = 1
                texc = 0.2
                qexc = 1.e-4
                xqu(n,kk) = xqenh(n,kk) + qexc
                suh(n,kk) = xsenh(n,kk) + cpd*texc
                xtu(n,kk) = (xsenh(n,kk)-geof(n,kk))*rcpd + texc
                xlu(n,kk) = 0.0
                ! Construct mixed layer for parcels emanating in lowest 60 hPa
                if ( pf(n,nk+1)-pf(n,kk-1) < 60.e2 ) then
                  xqu(n,kk) = 0.0
                  suh(n,kk) = 0.0
                  work1 = 0.0
                  do k = kk + 1 , kk - 1 , -1
                    if ( work1 < 50.e2 ) then
                      work2 = pf(n,k) - pf(n,k-1)
                      work1 = work1 + work2
                      xqu(n,kk) = xqu(n,kk) + xqenh(n,k)*work2
                      suh(n,kk) = suh(n,kk) + xsenh(n,k)*work2
                    end if
                  end do
                  xqu(n,kk) = xqu(n,kk)/work1 + qexc
                  suh(n,kk) = suh(n,kk)/work1 + cpd*texc
                  xtu(n,kk) = (suh(n,kk)-geof(n,kk))*rcpd + texc
                end if
                wu2h(n,kk) = 1.0
                !
                ! Determine buoyancy at lowest level
                !
                tvenh = (1.0+ep1*xqenh(n,kk)) * &
                         (xsenh(n,kk)-geof(n,kk))*rcpd
                tvuh = (1.0+ep1*xqu(n,kk))*xtu(n,kk)
                buoh(n,kk) = (tvuh-tvenh)*egrav/tvenh
              end if
            end do
          end if
        end if
        !----------------------------------------------
        ! 2. Do ascent in subcloud and layer,
        !    check for existence of condensation level,
        !    adjust t,q and l accordingly
        !    Check for buoyancy and set flags
        ! ---------------------------------------------
        ! ----------------------------------------------------------
        ! 2.1 Do the vertical ascent until velocity becomes negative
        ! ----------------------------------------------------------
        do k = kk - 1 , kt2 , -1
          is = 0
          if ( kk == nk ) then
            ! 1/z mixing for shallow
            do n = n1 , n2
              if ( llgo_on(n) ) then
                is = is + 1
                dz(n) = (geof(n,k)-geof(n,k+1))*regrav
                eps = c2/((geof(n,k)-geof(n,nk+1))*regrav) + epsadd
                zmix(n) = 0.5*dz(n)*eps
                xqf = (qf(n,k+1)+qf(n,k))*0.5
                sf = (xsenh(n,k+1)+xsenh(n,k))*0.5
                xtmp = 1.0/(1.0+zmix(n))
                xqu(n,k) = (xqu(n,k+1)*(1.0-zmix(n)) + &
                  2.0*zmix(n)*xqf)*xtmp
                suh(n,k) = (suh(n,k+1)*(1.0-zmix(n)) + &
                  2.0*zmix(n)*sf)*xtmp
                qold(n) = xqu(n,k)
                xtu(n,k) = (suh(n,k)-geof(n,k))*rcpd
                xph(n) = pf(n,k)
              end if
            end do
          else
            do n = n1 , n2
              if ( llgo_on(n) ) then
                is = is + 1
                dz(n) = (geof(n,k)-geof(n,k+1))*regrav
                xqf = (qf(n,k+1)+qf(n,k))*0.5
                sf = (xsenh(n,k+1)+xsenh(n,k))*0.5
                entrpen = merge(entrpen_lnd,entrpen_ocn,ldland(n))
                zmix(n) = 0.4*entrpen*dz(n) * &
                           min(1.0,(qs(n,k)/qs(n,nk))**3)
                xqu(n,k) = xqu(n,k+1)*(1.0-zmix(n)) + xqf*zmix(n)
                suh(n,k) = suh(n,k+1)*(1.0-zmix(n)) + sf*zmix(n)
                qold(n) = xqu(n,k)
                xtu(n,k) = (suh(n,k)-geof(n,k))*rcpd
                xph(n) = pf(n,k)
              end if
            end do
          end if
          if ( is == 0 ) exit
          ik = k
          icall = 1
          call moistadj(ik,xph,xtu,xqu,llgo_on,icall)
          do n = n1 , n2
            if ( llgo_on(n) ) then
              ! Add condensation to water
              dq = max(qold(n)-xqu(n,k),0.0)
              xlu(n,k) = xlu(n,k+1) + dq
              ! Freezing
              xlglac = dq*((1.0-xalpha(xtu(n,k))) - &
                       (1.0-xalpha(xtu(n,k+1))))
              ! Pseudo-Microphysics
              if ( kk == nk ) then
                ! No precip for shallow
                xlu(n,k) = min(xlu(n,k),5.e-3)
                ! Chose a more pseudo-adiabatic formulation as
                ! original overestimates water loading effect and
                ! therefore strongly underestimates cloud thickness
              else
                xlu(n,k) = 0.5*xlu(n,k)
              end if
              ! Update dry static energy after condensation + freezing
              suh(n,k) = cpd*(xtu(n,k)+wlhfocp*xlglac) + geof(n,k)
              ! Buoyancy on half and full levels
              tvuh = (1.0+ep1*xqu(n,k)-xlu(n,k))*xtu(n,k) + &
                      wlhfocp*xlglac
              tvenh = (1.0+ep1*xqenh(n,k)) * (xsenh(n,k)-geof(n,k))*rcpd
              buoh(n,k) = (tvuh-tvenh)*egrav/tvenh
              buof = (buoh(n,k)+buoh(n,k+1))*0.5
              ! Solve kinetic energy equation
              xtmp = 1.0/(1.0+2.0*xbw*zmix(n))
              wu2h(n,k) = (wu2h(n,k+1)*(1.0-2.0*xbw*zmix(n)) + &
                          2.0*xaw*buof*dz(n))*xtmp
              ! Compute pseudoadiabatique CAPE for diagnostics
              tvu2 = xtu(n,k)*(1.0+ep1*xqu(n,k))
              tven2 = tf(n,k)*(1.0+ep1*qf(n,k))
              if ( k == kk-1 ) then
                tvu1(n) = tvu2
                tven1(n) = tven2
              end if
              buof = (tvu2+tvu1(n)-tven1(n)-tven2)/tven2
              buof = buof*dz(n)*egrav
              xcape(n,kk) = xcape(n,kk) + max(0.0,buof)
              tvu1(n) = tvu2
              tven1(n) = tven2
              ! First layer with liquid water - find exact cloud base
              if ( xlu(n,k) > 0.0 .and. iilab(n,k+1) == 1 ) then
                ik = k + 1
                qsu = fesat(xtu(n,ik))/pf(n,ik)
                qsu = min(qsmax,qsu)
                cor = 1.0/(1.0-ep1*qsu)
                qsu = qsu*cor
                dq = min(0.0,xqu(n,ik)-qsu)
                alfaw = xalpha(xtu(n,ik))
                facw = c5les/((xtu(n,ik)-c4les)**2)
                faci = c5ies/((xtu(n,ik)-c4ies)**2)
                fac = alfaw*facw + (1.0-alfaw)*faci
                esdp = fesat(xtu(n,ik))/pf(n,ik)
                cor = 1.0/(1.0-ep1*esdp)
                dqsdt = fac*cor*qsu
                dtdp = rgas*xtu(n,ik)/(cpd*pf(n,ik))
                dp = dq/(dqsdt*dtdp)
                cbase(n) = pf(n,ik) + dp
                ! Chose nearest half level as cloud base
                pdifftop = cbase(n) - pf(n,k)
                pdiffbot = pf(n,k+1) - cbase(n)
                if ( pdifftop > pdiffbot .and. wu2h(n,k+1) > 0.0 ) then
                  kb = min(nk-1,k+1)
                  iilab(n,kb) = 2
                  iilab(n,k) = 2
                  ll_ldbase(n) = .true.
                  lldsc(n) = .true.
                  ibotsc(n) = kb
                  icbot(n) = kb
                  xlu(n,k+1) = 0.0
                else if ( pdifftop <= pdiffbot .and. &
                          wu2h(n,k) > 0.0 ) then
                  iilab(n,k) = 2
                  ll_ldbase(n) = .true.
                  lldsc(n) = .true.
                  ibotsc(n) = k
                  icbot(n) = k
                end if
                kb = icbot(n)
              end if
              ! Decide on presence of convection, cloud base and cloud
              ! top based on kinetic energy
              if ( wu2h(n,k) < 0.0 ) then
                llgo_on(n) = .false.
                if ( xlu(n,k+1) > 0.0 ) then
                  ictop(n) = k
                  lldcum(n) = .true.
                else
                  lldcum(n) = .false.
                end if
              else if ( xlu(n,k) > 0.0 ) then
                iilab(n,k) = 2
              else
                iilab(n,k) = 1
              end if
            end if
          end do
          if ( lmfdudv .and. kk == nk ) then
            do n = n1 , n2
              if ( .not. ll_ldbase(n) .and. llgo_on(n) ) then
                xuu(n,kk) = xuu(n,kk) + &
                  u(n,k)*(pf(n,k+1)-pf(n,k))
                xvu(n,kk) = xvu(n,kk) + &
                  v(n,k)*(pf(n,k+1)-pf(n,k))
              end if
            end do
          end if
        end do
        if ( kk == nk ) then
          ! Set values for departure level for PBL clouds = first model level
          do n = n1 , n2
            ldsc(n) = lldsc(n)
            if ( ldsc(n) ) then
              kbotsc(n) = ibotsc(n)
            else
              kbotsc(n) = -1
            end if
            llgo_on(n) = .false.
            kt = ictop(n)
            kb = icbot(n)
            lldeep(n) = pf(n,kb) - pf(n,kt)>rdepths
            if ( lldeep(n) ) lldcum(n) = .false. ! No deep allowed for KLEV
            lldeep(n) = .false.
            ! For deep convection start only at level NK-1
            ! and form mixed layer, so go on
            ! Test further for deep convective columns as not yet found
            if ( lldeep(n) ) llfirst(n) = .false.
            llgo_on(n) = .not. lldeep(n)
            if ( lldcum(n) ) then
              kcbot(n) = icbot(n)
              ictop0(n) = ictop(n)
              idpl(n) = iidpl(n)
              ldcum(n) = lldcum(n)
              wubase(n) = sqrt(max(wu2h(n,kb),0.0))
            else
              ictop0(n) = -1
              kcbot(n) = -1
              idpl(n) = nk - 1
              ldcum(n) = .false.
              wubase(n) = 0.0
            end if
          end do
          do k = nk , 1 , -1
            do n = n1 , n2
              kt = ictop(n)
              if ( k >= kt ) then
                ilab(n,k) = iilab(n,k)
                tu(n,k) = xtu(n,k)
                qu(n,k) = xqu(n,k)
                lu(n,k) = xlu(n,k)
              end if
            end do
          end do
        end if
        if ( kk < nk ) then
          llreset = .false.
          do n = n1 , n2
            if ( .not.lldeep(n) ) then
              kt = ictop(n)
              kb = icbot(n)
              ! Test on cloud thickness and buoyancy
              lldeep(n) = pf(n,kb) - pf(n,kt)>=rdepths
            end if
            llresetn(n) = lldeep(n) .and. llfirst(n)
            llreset = llreset .or. llresetn(n)
          end do
          if ( llreset ) then
            do k = nk , 1 , -1
              do n = n1 , n2
                ! Keep first departure level that produces deep cloud
                if ( llresetn(n) ) then
                  kt = ictop(n)
                  kb = iidpl(n)
                  if ( k <= kb .and. k >= kt ) then
                    ilab(n,k) = iilab(n,k)
                    tu(n,k) = xtu(n,k)
                    qu(n,k) = xqu(n,k)
                    lu(n,k) = xlu(n,k)
                  else
                    ilab(n,k) = 1
                    tu(n,k) = tf(n,k)
                    qu(n,k) = qf(n,k)
                    lu(n,k) = 0.0
                  end if
                  if ( k < kt ) ilab(n,k) = 0
                end if
              end do
            end do
          end if
          do n = n1 , n2
            if ( lldeep(n) .and. llfirst(n) ) then
              idpl(n) = iidpl(n)
              ictop0(n) = ictop(n)
              kcbot(n) = icbot(n)
              ldcum(n) = lldcum(n)
              ldsc(n) = .false.
              kbotsc(n) = -1
              kb = kcbot(n)
              wubase(n) = sqrt(max(wu2h(n,kb),0.0))
              ! No initialization of wind for deep here
              llfirst(n) = .false.
            end if
            llgo_on(n) = .not. lldeep(n)
          end do
        end if
      end do ! End of big loop for search of departure level
      ! Chose maximum CAPE value
      do n = n1 , n2
        cape(n) = maxval(xcape(n,:))
      end do
    end subroutine cloudbase
    !
    ! Compute convective transport of chemical tracers
    ! Explicit upstream and implicit solution of vertical advection
    ! depending on value of rmfsolct:
    !         0 = explicit
    !       0-1 = semi-implicit
    !       >=1 = implicit
    !
    ! For explicit solution: only one single iteration
    ! For implicit solution: first implicit solver, then explicit solver
    !                        To correct tendencies below cloud base
    !
    subroutine ctracer(ldcum,lddraf,mfu,mfd,pudrate,pddrate)
      implicit none
      logical , dimension(np) , intent(in) :: ldcum
      logical , dimension(np) , intent(in) :: lddraf
      real , dimension(np,nk) , intent(in) :: mfu
      real , dimension(np,nk) , intent(in) :: mfd
      real , dimension(np,nk) , intent(in) :: pudrate
      real , dimension(np,nk) , intent(in) :: pddrate
      integer :: ik , k , n , nt
      real :: zp , mfa , ximp , erate , posi
      real , dimension(:,:,:) , allocatable :: cen , cu , cd , xtenc , mfc
      real , dimension(:,:) , allocatable :: dp , bb , r1
      logical , dimension(:,:) , allocatable :: llcumask , llcumbas

      ximp = 1.0 - rmfsolct
      allocate (cen(np,nk,ntrac))   ! Half-level environmental values
      allocate (cu(np,nk,ntrac))    ! Updraft values
      allocate (cd(np,nk,ntrac))    ! Downdraft values
      allocate (xtenc(np,nk,ntrac)) ! Tendency
      allocate (mfc(np,nk,ntrac))   ! Fluxes
      allocate (dp(np,nk))          ! Pressure difference
      allocate (llcumask(np,nk))    ! Mask for convection
      !-----------------------------------------
      ! 0. Initialize Cumulus mask + some setups
      ! ----------------------------------------
      do k = 2 , nk
        do n = n1 , n2
          llcumask(n,k) = .false.
          if ( ldcum(n) ) then
            dp(n,k) = egrav/(pf(n,k+1)-pf(n,k))
            if ( k >= kctop(n)-1 ) llcumask(n,k) = .true.
          end if
        end do
      end do
      do nt = 1 , ntrac
        !---------------------------------------
        ! 1. Define tracers at full sigma levels
        ! --------------------------------------
        do k = 2 , nk
          ik = k - 1
          do n = n1 , n2
            cen(n,k,nt) = qtrac(n,k,nt)
            cd(n,k,nt) = qtrac(n,ik,nt)
            cu(n,k,nt) = qtrac(n,ik,nt)
            mfc(n,k,nt) = 0.0
            xtenc(n,k,nt) = 0.0
          end do
        end do
        do n = n1 , n2
          cu(n,nk,nt) = qtrac(n,nk,nt)
        end do
        !--------------------------
        ! 2. Compute updraft values
        ! -------------------------
        do k = nk - 1 , 3 , -1
          ik = k + 1
          do n = n1 , n2
            if ( llcumask(n,k) ) then
              erate = mfu(n,k) - mfu(n,ik) + pudrate(n,k)
              mfa = 1.0/max(cmfcmin,mfu(n,k))
              if ( k >= kctop(n) ) then
                cu(n,k,nt) = (mfu(n,ik)*cu(n,ik,nt) + &
                             erate*qtrac(n,k,nt) - &
                             pudrate(n,k)*cu(n,ik,nt))*mfa
              end if
            end if
          end do
        end do
        !----------------------------
        ! 3. Compute downdraft values
        ! ---------------------------
        do k = 3 , nk
          ik = k - 1
          do n = n1 , n2
            if ( lddraf(n) .and. k == idtop(n) ) then
              ! Note: in order to avoid final negative tracer values
              ! the allowed value of cd depends on the jump in mass flux
              ! at the LFS
              cd(n,k,nt) = 0.1*cu(n,k,nt) + 0.9*qtrac(n,ik,nt)
            else if ( lddraf(n) .and. k > idtop(n) ) then
              erate = -mfd(n,k) + mfd(n,ik) + pddrate(n,k)
              mfa = 1.0/min(-cmfcmin,mfd(n,k))
              cd(n,k,nt) = (mfd(n,ik)*cd(n,ik,nt) - &
                           erate*qtrac(n,ik,nt) + &
                           pddrate(n,k)*cd(n,ik,nt))*mfa
            end if
          end do
        end do
        ! In order to avoid negative Tracer at nk adjust cd
        k = nk
        ik = k - 1
        do n = n1 , n2
          if ( lddraf(n) ) then
            posi = -dp(n,k) *(mfu(n,k)*cu(n,k,nt) + &
              mfd(n,k)*cd(n,k,nt)-(mfu(n,k)+mfd(n,k))*qtrac(n,ik,nt))
            if ( qtrac(n,k,nt)+posi*dtc < 0.0 ) then
              mfa = 1.0/min(-cmfcmin,mfd(n,k))
              cd(n,k,nt) = ((mfu(n,k)+mfd(n,k))*qtrac(n,ik,nt) - &
                mfu(n,k)*cu(n,k,nt)+qtrac(n,k,nt) / &
                (dtc*dp(n,k)))*mfa
            end if
          end if
        end do
      end do

      do nt = 1 , ntrac
        !------------------
        ! 4. Compute fluxes
        ! -----------------
        do k = 2 , nk
          ik = k - 1
          do n = n1 , n2
            if ( llcumask(n,k) ) then
              mfa = mfu(n,k) + mfd(n,k)
              mfc(n,k,nt) = mfu(n,k)*cu(n,k,nt) + &
                mfd(n,k)*cd(n,k,nt) - ximp*mfa*cen(n,ik,nt)
            end if
          end do
        end do
        !----------------------------
        ! 5. Compute tendencies = rhs
        ! ---------------------------
        do k = 2 , nk - 1
          ik = k + 1
          do n = n1 , n2
            if ( llcumask(n,k) ) then
              xtenc(n,k,nt) = dp(n,k)*(mfc(n,ik,nt)-mfc(n,k,nt))
            end if
          end do
        end do
        k = nk
        do n = n1 , n2
          if ( ldcum(n) ) xtenc(n,k,nt) = -dp(n,k)*mfc(n,k,nt)
        end do
      end do
      if ( abs(rmfsolct) < almostzero ) then
        !---------------------
        ! 6. Update tendencies
        ! --------------------
        do nt = 1 , ntrac
          do k = 2 , nk
            do n = n1 , n2
              if ( llcumask(n,k) ) then
                tenc(n,k,nt) = tenc(n,k,nt)+xtenc(n,k,nt)
              end if
            end do
          end do
        end do
      else
        !---------------------
        ! 7. Implicit solution
        ! ---------------------
        ! Fill bi-diagonal Matrix vectors A=k-1, B=k;
        ! tenc corresponds to the RHS ("constants") of the equation
        ! The solution is in R1
        allocate (bb(np,nk))
        allocate (r1(np,nk))
        allocate (llcumbas(np,nk))
        llcumbas(:,:) = .false.
        bb(:,:) = 1.0
        do nt = 1 , ntrac
          ! Fill vectors A, B and RHS
          do k = 2 , nk
            ik = k + 1
            do n = n1 , n2
              llcumbas(n,k) = llcumask(n,k)
              if ( llcumbas(n,k) ) then
                zp = rmfsolct*dp(n,k)*dtc
                mfc(n,k,nt) = -zp*(mfu(n,k)+mfd(n,k))
                xtenc(n,k,nt) = xtenc(n,k,nt)*dtc + qtrac(n,k,nt)
                ! for implicit solution including tendency source term
                if ( k < nk ) then
                  bb(n,k) = 1.0 + zp*(mfu(n,ik)+mfd(n,ik))
                else
                  bb(n,k) = 1.0
                end if
              end if
            end do
          end do
          call solver(kctop,llcumbas,mfc(:,:,nt),bb,xtenc(:,:,nt),r1)
          ! Compute tendencies
          do k = 2 , nk
            do n = n1 , n2
              !  for implicit solution including tendency source term
              !  tenc(n,k,nt) = (r1(n,k)-qtrac(n,k,nt))/dtc
              if ( llcumbas(n,k) ) then
                tenc(n,k,nt) = tenc(n,k,nt) + (r1(n,k)-qtrac(n,k,nt))/dtc
              end if
            end do
          end do
        end do
        deallocate (llcumbas)
        deallocate (bb)
        deallocate (r1)
      end if

      deallocate (llcumask)
      deallocate (dp)
      deallocate (mfc)
      deallocate (xtenc)
      deallocate (cd)
      deallocate (cu)
      deallocate (cen)
    end subroutine ctracer

    pure real function xmin(x,y)
      implicit none
      real , intent(in) :: x , y
      xmin = y - 0.5*(abs(x-y)-(x-y))
    end function xmin
    pure real function lwocp(t)
      implicit none
      real , intent(in) :: t
      real :: gtzero
      gtzero = max(0.0,sign(1.0,t-tzero))
      lwocp = gtzero*wlhvocp + (1.0-gtzero)*wlhsocp
    end function lwocp
    pure real function xalpha(t)
      implicit none
      real , intent(in) :: t
      xalpha = min(1.0,((max(rtice,min(rtwat,t))-rtice)*rtwat_rtice_r)**2)
    end function xalpha
    !
    ! Magnus Tetens formula
    !
    pure real function fesat(t)
      implicit none
      real , intent(in) :: t
      real :: xa
      xa = xalpha(t)
      fesat = c2es*(xa*exp((c3les*((t-tzero)/(t-c4les)))) + &
            (1.0-xa)*exp((c3ies*((t-tzero)/(t-c4ies)))))
    end function fesat
    pure real function fdqsat(t)
      implicit none
      real , intent(in) :: t
      real :: xa
      xa = xalpha(t)
      fdqsat = xa*c5alvcp*(1.0/(t-c4les)**2) + &
              (1.0-xa)*c5alscp*(1.0/(t-c4ies)**2)
    end function fdqsat
    pure real function mlwocp(t)
      implicit none
      real , intent(in) :: t
      real :: xa
      xa = xalpha(t)
      mlwocp = xa*wlhvocp+(1.0-xa)*wlhsocp
    end function mlwocp
    pure real function mlw(t)
      implicit none
      real , intent(in) :: t
      real :: xa
      xa = xalpha(t)
      mlw = xa*wlhv+(1.0-xa)*wlhs
    end function mlw
    pure real function esw(t)
      implicit none
      real , intent(in) :: t
      esw = c3les*(t-tzero)/(t-c4les)
    end function esw
    pure real function esi(t)
      implicit none
      real , intent(in) :: t
      esi = c3ies*(t-tzero)/(t-c4ies)
    end function esi
  end subroutine ntiedtke

end module convection_tiedtke_mol
! vim: tabstop=8 expandtab shiftwidth=2 softtabstop=2
