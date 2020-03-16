!>    \file 
!>
!>    \brief Arrays for model input/output of basic aerosol properties.
!>
!>    \author
!>    K. von Salzen 
!
!-----------------------------------------------------------------------
!
      MODULE SDINFO
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT NONE 
!
      INTEGER, PARAMETER :: IMAXR=10
      TYPE SPEC
        REAL :: NUM,SIG,MODR,MFR
      END TYPE SPEC
      TYPE SMODE
        TYPE(SPEC), DIMENSION(IMAXR) :: TP
        REAL :: NUM,SIG,MODR
      END TYPE SMODE
      TYPE SDINFT
        TYPE(SMODE), DIMENSION(IMAXR) :: MODE
      END TYPE SDINFT
      TYPE SDINFBT
        INTEGER :: NPNT,KEXTT,KINTT,IMODEE,IMODEI
      END TYPE SDINFBT
      TYPE (SDINFT) :: SDINT,SDEXT
      TYPE (SDINFBT) :: SD
!
      REAL, ALLOCATABLE, DIMENSION(:,:) :: CINUM,CISIG,CIMODR
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: CENUM,CESIG,CEMODR,CIMFR
!
      END MODULE SDINFO
