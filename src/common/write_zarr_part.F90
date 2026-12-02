!------------------------------------------------------------------------------
! moloch360: direct output of post-processed fields for a Zarr store
!------------------------------------------------------------------------------
! Called by WRITE_GRIB2_DATA (write_grib2_data.F90) for every field on a
! horizontal grid, when ZARR_PARTS_ON is true (OUTPUT_FORMAT_ZARR in postmoloch.inp).
!
! Each run of postmoloch processes one forecast instant, and many instants are
! processed at the same time by different processes: a Zarr store cannot be
! completed by one of them (number of instants, value ranges, metadata).
! So each process writes its "part" in its own directory
!
!   zarr_parts/<name of the grib2 file without extension>/
!     NNNN.bin    one field = one Zarr chunk: 32 bit little endian reals, rows from
!                 south to north, compressed with zlib (the same chunks grib2zarr.py writes)
!     index.txt   one line per field: name, level, validity, grid, minimum and maximum
!
! and zarr_viewer/parts2zarr.py, after the last instant, assembles the store
! (links the chunks, writes the metadata). No Zarr library is needed here.
!
! Names, units and levels are asked to ecCodes for the grib message just coded
! from the same field: they are the same that grib2zarr.py reads from the grib2 files.
!------------------------------------------------------------------------------

MODULE ZARR_PART

USE ISO_C_BINDING
IMPLICIT NONE

INTEGER, PARAMETER :: ZARR_UNIT=37, ZARR_LEVEL=5
CHARACTER (LEN=300) :: ZARR_PART_DIR=" "
INTEGER :: ZARR_NFIELD=0

INTERFACE
  INTEGER(C_INT) FUNCTION COMPRESS2 (DEST, DESTLEN, SOURCE, SOURCELEN, LEVEL) BIND(C, NAME='compress2')
    IMPORT :: C_INT, C_LONG, C_PTR
    TYPE(C_PTR), VALUE :: DEST, SOURCE
    INTEGER(C_LONG) :: DESTLEN
    INTEGER(C_LONG), VALUE :: SOURCELEN
    INTEGER(C_INT), VALUE :: LEVEL
  END FUNCTION COMPRESS2
END INTERFACE

END MODULE ZARR_PART

!------------------------------------------------------------------------------

SUBROUTINE ZARR_PART_OPEN (GRIB_FILE_NAME)

! Creates the directory of the part and opens its index

USE ZARR_PART
IMPLICIT NONE

CHARACTER (LEN=*) :: GRIB_FILE_NAME
INTEGER :: I, IERR

 I = INDEX(GRIB_FILE_NAME, ".grib2", BACK=.TRUE.)
 IF (I == 0) I = LEN_TRIM(GRIB_FILE_NAME)+1
 ZARR_PART_DIR = "zarr_parts/"//GRIB_FILE_NAME(1:I-1)
 ZARR_NFIELD = 0

 CALL EXECUTE_COMMAND_LINE ("mkdir -p "//TRIM(ZARR_PART_DIR), EXITSTAT=IERR)
 IF (IERR /= 0) THEN
   PRINT *,"Zarr output: cannot create directory ",TRIM(ZARR_PART_DIR),", stop"
   STOP 1
 ENDIF

! The index is written with a temporary name: index.txt exists only when the part is complete

 OPEN (ZARR_UNIT, FILE=TRIM(ZARR_PART_DIR)//"/index.tmp", STATUS="REPLACE", FORM="FORMATTED", RECL=2000)

END SUBROUTINE ZARR_PART_OPEN

!------------------------------------------------------------------------------

SUBROUTINE ZARR_PART_FIELD (IGRIB, VALUE, NSIZE, BITMAP, VALMISS)

! Writes one field: a compressed chunk and a line of the index.
! IGRIB: ecCodes handle of the grib message coded from the same field

USE eccodes
USE ZARR_PART
USE, INTRINSIC :: IEEE_ARITHMETIC
IMPLICIT NONE

INTEGER :: IGRIB, NSIZE
REAL*4, DIMENSION(NSIZE) :: VALUE
LOGICAL :: BITMAP
REAL*4 :: VALMISS

REAL(C_FLOAT), DIMENSION(:), ALLOCATABLE, TARGET :: BUF
INTEGER(C_INT8_T), DIMENSION(:), ALLOCATABLE, TARGET :: ZBUF
INTEGER(C_LONG) :: NIN, NOUT
INTEGER :: IERR, I, IDISC, ICAT, INUM, LEVEL, ISCALED, ISCALEF, IDATE, ITIME, NI, NJ, JSCAN
REAL*8 :: LAT0, LON0, DI, DJ
REAL*4 :: VMIN, VMAX, VNAN
CHARACTER (LEN=60) :: SHORTNAME, LEVTYPE, STEPRANGE, GRIDTYPE, UNITS
CHARACTER (LEN=200) :: LONGNAME
CHARACTER (LEN=20) :: FNAME
CHARACTER (LEN=1), PARAMETER :: T=ACHAR(9)

 SHORTNAME="unknown"; LEVTYPE="unknown"; STEPRANGE="0"; GRIDTYPE="unknown"; UNITS="unknown"; LONGNAME="unknown"
 LEVEL=0; ISCALED=0; ISCALEF=0

 CALL GRIB_GET (IGRIB, 'shortName', SHORTNAME, IERR)
 CALL GRIB_GET (IGRIB, 'name', LONGNAME, IERR)
 CALL GRIB_GET (IGRIB, 'units', UNITS, IERR)
 CALL GRIB_GET (IGRIB, 'typeOfLevel', LEVTYPE, IERR)
 CALL GRIB_GET (IGRIB, 'level', LEVEL, IERR)
 CALL GRIB_GET (IGRIB, 'scaledValueOfFirstFixedSurface', ISCALED, IERR)
 IF (IERR /= 0) ISCALED = 0
 CALL GRIB_GET (IGRIB, 'scaleFactorOfFirstFixedSurface', ISCALEF, IERR)
 IF (IERR /= 0) ISCALEF = 0
 CALL GRIB_GET (IGRIB, 'stepRange', STEPRANGE, IERR)
 CALL GRIB_GET (IGRIB, 'gridType', GRIDTYPE, IERR)
 CALL GRIB_GET (IGRIB, 'discipline', IDISC)
 CALL GRIB_GET (IGRIB, 'parameterCategory', ICAT)
 CALL GRIB_GET (IGRIB, 'parameterNumber', INUM)
 CALL GRIB_GET (IGRIB, 'dataDate', IDATE)
 CALL GRIB_GET (IGRIB, 'dataTime', ITIME)
 CALL GRIB_GET (IGRIB, 'Ni', NI)
 CALL GRIB_GET (IGRIB, 'Nj', NJ)
 CALL GRIB_GET (IGRIB, 'jScansPositively', JSCAN)
 CALL GRIB_GET (IGRIB, 'latitudeOfFirstGridPointInDegrees', LAT0)
 CALL GRIB_GET (IGRIB, 'longitudeOfFirstGridPointInDegrees', LON0)
 CALL GRIB_GET (IGRIB, 'iDirectionIncrementInDegrees', DI)
 CALL GRIB_GET (IGRIB, 'jDirectionIncrementInDegrees', DJ)

! Values: missing data become NaN (fill value of the Zarr arrays)

 ALLOCATE (BUF(NSIZE))
 VNAN = IEEE_VALUE(VNAN, IEEE_QUIET_NAN)
 VMIN = HUGE(VMIN); VMAX = -HUGE(VMAX)
 DO I=1,NSIZE
   IF (BITMAP .AND. VALUE(I) == VALMISS) THEN
     BUF(I) = VNAN
   ELSE
     BUF(I) = VALUE(I)
     VMIN = MIN(VMIN, VALUE(I)); VMAX = MAX(VMAX, VALUE(I))
   ENDIF
 ENDDO
 IF (VMIN > VMAX) THEN ! all values are missing
   VMIN = 0.; VMAX = 0.
 ENDIF

! Chunk compressed with zlib

 NIN = INT(NSIZE, C_LONG)*4_C_LONG
 NOUT = NIN + NIN/1000_C_LONG + 64_C_LONG
 ALLOCATE (ZBUF(NOUT))
 IERR = COMPRESS2 (C_LOC(ZBUF), NOUT, C_LOC(BUF), NIN, INT(ZARR_LEVEL, C_INT))
 IF (IERR /= 0) THEN
   PRINT *,"Zarr output: zlib compression error ",IERR,", stop"
   STOP 1
 ENDIF

 ZARR_NFIELD = ZARR_NFIELD+1
 WRITE (FNAME,'(I4.4,A)') ZARR_NFIELD,".bin"
 OPEN (ZARR_UNIT+1, FILE=TRIM(ZARR_PART_DIR)//"/"//TRIM(FNAME), ACCESS="STREAM", FORM="UNFORMATTED", STATUS="REPLACE")
 WRITE (ZARR_UNIT+1) ZBUF(1:NOUT)
 CLOSE (ZARR_UNIT+1)
 DEALLOCATE (BUF, ZBUF)

! Index line, fields separated by tabulations:
! file, shortName, discipline, category, number, typeOfLevel, level, scaled value and scale factor of
! the first surface, stepRange, dataDate, dataTime, Ni, Nj, first latitude and longitude, increments,
! jScansPositively, gridType, minimum, maximum, units, name

 WRITE (ZARR_UNIT,'(2(A,A),3(I0,A),A,A,3(I0,A),A,A,4(I0,A),4(F0.6,A),I0,A,A,A,2(ES16.8,A),A,A,A)') &
 TRIM(FNAME),T, TRIM(SHORTNAME),T, IDISC,T, ICAT,T, INUM,T, TRIM(LEVTYPE),T, LEVEL,T, ISCALED,T, ISCALEF,T, &
 TRIM(STEPRANGE),T, IDATE,T, ITIME,T, NI,T, NJ,T, LAT0,T, LON0,T, DI,T, DJ,T, JSCAN,T, TRIM(GRIDTYPE),T, &
 VMIN,T, VMAX,T, TRIM(UNITS),T, TRIM(LONGNAME)

END SUBROUTINE ZARR_PART_FIELD

!------------------------------------------------------------------------------

SUBROUTINE ZARR_PART_CLOSE

! Closes the index and gives it its final name: the part is complete

USE ZARR_PART
IMPLICIT NONE

INTEGER :: IERR

 CLOSE (ZARR_UNIT)
 CALL EXECUTE_COMMAND_LINE ("mv "//TRIM(ZARR_PART_DIR)//"/index.tmp "//TRIM(ZARR_PART_DIR)//"/index.txt", EXITSTAT=IERR)
 IF (IERR /= 0) THEN
   PRINT *,"Zarr output: cannot write ",TRIM(ZARR_PART_DIR),"/index.txt, stop"
   STOP 1
 ENDIF

 PRINT *,ZARR_NFIELD,' 2D data fields are written for the Zarr store in ',TRIM(ZARR_PART_DIR)

END SUBROUTINE ZARR_PART_CLOSE
