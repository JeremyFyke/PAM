!>    \file
!>    \brief Initial aerosol information
!
!----------------------------------------------------------------------- 
      MODULE COMPAR
!-----------------------------------------------------------------------
!
      IMPLICIT NONE
!
!     * BASIC PARAMETERS.
!
      INTEGER, PARAMETER :: KEXTT   =  4   !< Number of externally mixed species
      INTEGER, PARAMETER :: KINTT   =  3   !< Number of internally mixed species
      INTEGER, PARAMETER :: ISAINTT =  3   !< Internally mixed section index
      INTEGER, PARAMETER :: NRMFLD  =  2   !< Maximum number of fields for averaging of results
      INTEGER, PARAMETER :: IAVGPRD = 24   !< Number of time steps in averaging time period
      INTEGER, PARAMETER :: IUPDATP = 12   !< Number of time steps between updates of averaged results
!
!     * EXTRA OUTPUT.
!
      INTEGER, PARAMETER :: ISDNUM  = 22         
      INTEGER, PARAMETER :: ISDIAG  = 22   !< Number of diagnostic sections 
      LOGICAL :: KXTRA1                    !< Switch for PLA extra output, type 1
      LOGICAL :: KXTRA2                    !< Switch for PLA extra output, type 2
!
!     * EXTRA OUTPUT FOR MINERAL DUST.
!
      INTEGER, PARAMETER :: ISDUST  = 22   !< Extra output for mineral dust
!
      END MODULE COMPAR
