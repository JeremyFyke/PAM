!>\file 
!>\brief Arrays for characterisation of properties of internally and
!>       externally mixed aerosols. These arrays use a different (i.e.
!>       generally higher) number of sections than the basic PLA arrays.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE SCPARM
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE MBNDS
!
      IMPLICIT NONE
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
