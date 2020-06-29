!>\file 
!>\brief Basic array dimensions.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE PSIZES
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 10/2010 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
!       USE RUNINFO
!
      IMPLICIT NONE
!
!-----------------------------------------------------------------------
!     * Number of grid points in horizontal direction
      INTEGER :: ILG
!     * Vertical levels in driving atmospheric model.
      INTEGER :: ILEV
      INTEGER :: ILEVP1
      INTEGER :: LEVS
!     * Array dimensions for PLA aerosol calculations
      INTEGER :: MSGT
      INTEGER :: MSGP1
      INTEGER :: MSGP2
!     * Tracers
      INTEGER, parameter :: NTRAC  = 29                            ! number of all tracers
      INTEGER, parameter :: NTRACP = 24                            ! number of aerosol tracers
!     * Number of distinct canopy types in class
      INTEGER, PARAMETER :: ICAN = 4
!
      END MODULE PSIZES
