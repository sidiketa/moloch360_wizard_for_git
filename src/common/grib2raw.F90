! Legge un file GRIB (qualsiasi impacchettamento che ecCodes sappia leggere) su griglia regolare lat-lon,
! ritaglia ogni campo su un'area e lo scrive come reali a 4 byte. Con raw2grib2 serve a "adattare" dati di
! altri centri (script/get_data.py): qui si decodifica, la' si riscrive nel formato che premoloch si aspetta.
! uso:  grib2raw GRIB OVEST EST SUD NORD ELENCO DATI
!   ELENCO  testo: prima riga  ni nj lon0 lat0 lon1 lat1 dlon dlat ; poi una riga per campo:
!           shortName  typeOfFirstFixedSurface  level  dataDate  dataTime  step
!   DATI    i campi ritagliati, ni*nj reali a 4 byte ciascuno, righe da sud a nord, punti da ovest a est
! I dati ECMWF "open data" sono impacchettati CCSDS: serve un ecCodes compilato con libaec (ENABLE_AEC).
program grib2raw
  use eccodes
  implicit none
  character(len=512) :: fin, flist, fdat, arg
  character(len=32) :: sname
  integer :: ifile, igrib, iret, ni, nj, no_i, no_j, i, j, ii, jj, jscan, iscan, ltype, level, idate, itime, istep, nmsg, iu, ierr
  real(kind=8) :: w, e, s, n, lon0, lat0, dlon, dlat, lon, lat
  real(kind=4), allocatable :: v(:), o(:)
  call get_command_argument(1, fin)
  call get_command_argument(2, arg); read(arg,*) w
  call get_command_argument(3, arg); read(arg,*) e
  call get_command_argument(4, arg); read(arg,*) s
  call get_command_argument(5, arg); read(arg,*) n
  call get_command_argument(6, flist); call get_command_argument(7, fdat)
  call codes_open_file(ifile, trim(fin), 'r')
  open(newunit=iu, file=trim(flist), status='replace', action='write')
  open(21, file=trim(fdat), access='stream', form='unformatted', status='replace', action='write')
  nmsg = 0
  do
    call codes_grib_new_from_file(ifile, igrib, iret)
    if (iret /= 0) exit
    call codes_get(igrib, 'Ni', ni); call codes_get(igrib, 'Nj', nj)
    call codes_get(igrib, 'longitudeOfFirstGridPointInDegrees', lon0)
    call codes_get(igrib, 'latitudeOfFirstGridPointInDegrees', lat0)
    call codes_get(igrib, 'iDirectionIncrementInDegrees', dlon)
    call codes_get(igrib, 'jDirectionIncrementInDegrees', dlat)
    call codes_get(igrib, 'iScansNegatively', iscan); call codes_get(igrib, 'jScansPositively', jscan)
    if (iscan /= 0) stop 'grib2raw: griglia con longitudini decrescenti non gestita'
    call codes_get(igrib, 'shortName', sname)
    call codes_get(igrib, 'typeOfFirstFixedSurface', ltype)
    call codes_get(igrib, 'level', level)
    call codes_get(igrib, 'dataDate', idate); call codes_get(igrib, 'dataTime', itime); call codes_get(igrib, 'stepRange', istep, ierr)
    if (ierr /= 0) istep = 0
    no_i = nint((e - w) / dlon) + 1; no_j = nint((n - s) / dlat) + 1
    if (nmsg == 0) then
      allocate(v(ni*nj), o(no_i*no_j))
      write(iu,'(2i6,6f12.5)') no_i, no_j, modulo(w, 360.d0), s, modulo(e, 360.d0), n, dlon, dlat
    else if (size(v) /= ni*nj) then
      stop 'grib2raw: i campi non sono tutti sulla stessa griglia'
    endif
    call codes_get(igrib, 'values', v, ierr)
    if (ierr /= 0) then
      print *, 'grib2raw: valori non leggibili (', trim(sname), '): se e'' impacchettamento CCSDS serve ecCodes con libaec'
      stop 3
    endif
    do j = 1, no_j
      lat = s + (j - 1) * dlat
      if (jscan == 1) then
        jj = nint((lat - lat0) / dlat)
      else
        jj = nint((lat0 - lat) / dlat)
      endif
      if (jj < 0 .or. jj > nj - 1) stop 'grib2raw: area fuori dalla griglia in latitudine'
      do i = 1, no_i
        lon = w + (i - 1) * dlon
        ii = nint(modulo(lon - lon0, 360.d0) / dlon)
        if (ii > ni - 1) then
          if (abs(ni * dlon - 360.d0) < 1.d-6) then
            ii = ii - ni
          else
            stop 'grib2raw: area fuori dalla griglia in longitudine'
          endif
        endif
        o(i + (j - 1) * no_i) = v(ii + 1 + jj * ni)
      enddo
    enddo
    write(21) o
    write(iu,'(a,1x,i4,1x,i8,1x,i9,1x,i5,1x,i5)') trim(sname), ltype, level, idate, itime, istep
    nmsg = nmsg + 1
    call codes_release(igrib)
  enddo
  call codes_close_file(ifile)
  print '(a,i0,a)', 'grib2raw: ', nmsg, ' campi ritagliati'
end program grib2raw
