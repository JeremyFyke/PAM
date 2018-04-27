      MODULE SCPARM
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     ARRAYS FOR CHARACTERISATION OF PROPERTIES OF INTERNALLY AND
!     EXTERNALLY MIXED AEROSOLS. THESE ARRAYS USE A DIFFERENT (I.E.
!     GENERALLY HIGHER) NUMBER OF SECTIONS THAN THE BASIC PLA ARRAYS.
!
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE MBNDS
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
      INTEGER, PARAMETER :: ISESCB=3
!      INTEGER, PARAMETER :: ISESCB=1
      INTEGER, PARAMETER :: ISESC=2*ISESCB ! TOTAL NUMBER OF SUB-SECTIONS
      INTEGER :: ISEXT,ISINT,ISEXTB,ISINTB
      DATA ISEXT  / 0 /
      DATA ISINT  / 0 /
      DATA ISEXTB / 0 /
      DATA ISINTB / 0 /
!
      INTEGER, ALLOCATABLE,  DIMENSION(:) :: CEKX,CEIS,CEISVL,CEISVR
      INTEGER, ALLOCATABLE,  DIMENSION(:) :: CIIS,CIISVL,CIISVR
      REAL, ALLOCATABLE, DIMENSION(:) :: CIDRYRC,CIDRYRB, &
                                         CEDRYRC,CEDRYRB
      TYPE(BNDS), ALLOCATABLE, DIMENSION(:) :: CIPHI,CIDRYR, &
                                               CEPHI,CEDRYR
!
      END MODULE SCPARM
