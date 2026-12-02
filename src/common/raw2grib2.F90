! Scrive file GRIB2 "tipo ECMWF" (centro 98) da campi grezzi su griglia regolare lat-lon.
! uso:  raw2grib2 CONTROLLO DATI USCITA
!   CONTROLLO  file di testo:
!       ni nj
!       lon0 lat0 lon1 lat1 dlon dlat        (gradi; lon tra 0 e 360; primo punto = angolo SO)
!       dataDate dataTime ore                (YYYYMMDD HHMM di inizio e scadenza in ore, come nei file GFS)
!       nmsg
!       nmsg righe:  disciplina categoria numero  tipo1 scala1 valore1  tipo2 scala2 valore2   (tipo2 = 255: nessuna)
!   DATI       nmsg campi di ni*nj reali a 4 byte, righe da sud a nord, punti da ovest a est
program raw2grib2
  use eccodes
  implicit none
  character(len=512) :: fctl, fdat, fout
  integer :: ni, nj, nmsg, idate, itime, ifc, m, ifile, igrib, iu, ios
  integer :: disc, cat, num, lt1, sf1, sv1, lt2, sf2, sv2
  real(kind=8) :: lon0, lat0, lon1, lat1, dlon, dlat
  real(kind=4), allocatable :: v(:)
  call get_command_argument(1, fctl); call get_command_argument(2, fdat); call get_command_argument(3, fout)
  open(newunit=iu, file=trim(fctl), status='old', action='read')
  read(iu,*) ni, nj
  read(iu,*) lon0, lat0, lon1, lat1, dlon, dlat
  read(iu,*) idate, itime, ifc
  read(iu,*) nmsg
  allocate(v(ni*nj))
  open(21, file=trim(fdat), access='stream', form='unformatted', status='old', action='read')
  call codes_open_file(ifile, trim(fout), 'w')
  do m = 1, nmsg
    read(iu,*) disc, cat, num, lt1, sf1, sv1, lt2, sf2, sv2
    read(21, iostat=ios) v
    if (ios /= 0) stop 'dati insufficienti'
    call codes_grib_new_from_samples(igrib, 'regular_ll_sfc_grib2')
    call codes_set(igrib, 'centre', 98)
    call codes_set(igrib, 'significanceOfReferenceTime', 0)
    call codes_set(igrib, 'dataDate', idate)
    call codes_set(igrib, 'dataTime', itime)
    call codes_set(igrib, 'typeOfProcessedData', 0)
    call codes_set(igrib, 'Ni', ni)
    call codes_set(igrib, 'Nj', nj)
    call codes_set(igrib, 'iScansNegatively', 0)
    call codes_set(igrib, 'jScansPositively', 1)
    call codes_set(igrib, 'latitudeOfFirstGridPointInDegrees', lat0)
    call codes_set(igrib, 'longitudeOfFirstGridPointInDegrees', lon0)
    call codes_set(igrib, 'latitudeOfLastGridPointInDegrees', lat1)
    call codes_set(igrib, 'longitudeOfLastGridPointInDegrees', lon1)
    call codes_set(igrib, 'iDirectionIncrementInDegrees', dlon)
    call codes_set(igrib, 'jDirectionIncrementInDegrees', dlat)
    call codes_set(igrib, 'productDefinitionTemplateNumber', 0)
    call codes_set(igrib, 'discipline', disc)
    call codes_set(igrib, 'parameterCategory', cat)
    call codes_set(igrib, 'parameterNumber', num)
    call codes_set(igrib, 'typeOfGeneratingProcess', 0)
    call codes_set(igrib, 'indicatorOfUnitOfTimeRange', 1)
    call codes_set(igrib, 'forecastTime', ifc)
    call codes_set(igrib, 'typeOfFirstFixedSurface', lt1)
    call codes_set(igrib, 'scaleFactorOfFirstFixedSurface', sf1)
    call codes_set(igrib, 'scaledValueOfFirstFixedSurface', sv1)
    if (lt2 /= 255) then
      call codes_set(igrib, 'typeOfSecondFixedSurface', lt2)
      call codes_set(igrib, 'scaleFactorOfSecondFixedSurface', sf2)
      call codes_set(igrib, 'scaledValueOfSecondFixedSurface', sv2)
    else
      call codes_set(igrib, 'typeOfSecondFixedSurface', 255)
      call codes_set_missing(igrib, 'scaleFactorOfSecondFixedSurface')
      call codes_set_missing(igrib, 'scaledValueOfSecondFixedSurface')
    endif
    call codes_set(igrib, 'bitsPerValue', 24)
    call codes_set(igrib, 'values', v)
    call codes_write(igrib, ifile)
    call codes_release(igrib)
  enddo
  call codes_close_file(ifile)
  print '(a,i0,a,a)', 'scritti ', nmsg, ' messaggi in ', trim(fout)
end program raw2grib2
