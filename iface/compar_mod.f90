!>    \file
!>    \brief Initial timing and aerosol information
!
!----------------------------------------------------------------------- 
      MODULE COMPAR
!
      IMPLICIT NONE
!
!     * BASIC TIMING PARAMETERS.
!
      INTEGER, PARAMETER :: PAMFQ   = 1          !< Run all of PAM every PAMFQ time steps
      INTEGER, PARAMETER :: IAVGPRD = 24/PAMFQ   !< Number of time steps in averaging time period
      INTEGER, PARAMETER :: IUPDATP = 12/PAMFQ   !< Number of time steps between updates of averaged results
      INTEGER, PARAMETER :: ICFRQ   = 12/PAMFQ   !< Number of time steps between calls of activation code
!
!     * BASIC AEROSOL PARAMETERS.
!
      INTEGER, PARAMETER :: KEXTT   =  4   !< Number of externally mixed species
      INTEGER, PARAMETER :: KINTT   =  3   !< Number of internally mixed species
      INTEGER, PARAMETER :: ISAINTT =  3   !< Internally mixed section index
      INTEGER, PARAMETER :: NRMFLD  =  2   !< Maximum number of fields for averaging of results
!
!     * EXTRA OUTPUT.
!
#if defined(GM_PAM)
      INTEGER, PARAMETER :: ISDNUM  = 30
#else
      INTEGER, PARAMETER :: ISDNUM  = 22
#endif

#if defined(GM_PAM)
      INTEGER, PARAMETER :: ISDIAG  = 30
#else
      INTEGER, PARAMETER :: ISDIAG  = 22
#endif

      LOGICAL :: KXTRA1, KXTRA2
!
!     * EXTRA OUTPUT FOR MINERAL DUST.
!
#if defined(GM_PAM)
      INTEGER, PARAMETER :: ISDUST  = 96
#else
      INTEGER, PARAMETER :: ISDUST  = 22
#endif
!
      END MODULE COMPAR
