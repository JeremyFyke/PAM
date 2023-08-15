!>    \file
!>    \brief Initial aerosol information
!
!-----------------------------------------------------------------------
module compar
  !
  implicit none
  !
  !     * basic parameters.
  !
  integer, parameter :: kextt   =  4 !< Number of externally mixed species
  integer, parameter :: kintt   =  3 !< Number of internally mixed species
  integer, parameter :: isaintt =  3 !< Internally mixed section index
  integer, parameter :: nrmfld  =  2 !< Maximum number of fields for averaging of results
  !
  !     * Timing parameters (
  ! NOTE: Default values provided below could be changed at driving model initilization,
  !       based on the "pam_step_factor" provided in the input namelist.
  !
  integer :: iavgprd = 24 !< Number of time steps in averaging time period
  integer :: iupdatp = 12 !< Number of time steps between updates of averaged results
  integer :: icfrq   = 12 !< Number of time steps between calls of activation code
  integer :: pamfq   = 1  !< PAM time step factor relative to the driving model
  !
  !     * extra output.
  !
#if defined(SCM_PAM)
  integer, parameter :: isdnum  = 22 !<
#else
  integer, parameter :: isdnum  = 30 !<
#endif

#if defined(GM_PAM)
  integer, parameter :: isdiag  = 30 !<
#else
  integer, parameter :: isdiag  = 22 !<
#endif

  logical :: kxtra1 !<
  logical :: kxtra2 !<
  !
  !     * extra output for mineral dust.
  !
#if defined(SCM_PAM)
  integer, parameter :: isdust  = 22 !<
#else
  integer, parameter :: isdust  = 96 !<
#endif
  !
end module compar
