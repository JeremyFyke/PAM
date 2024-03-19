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
  integer            :: kintt        !< Number of internally mixed species
  integer, parameter :: isaintt =  3 !< Internally mixed section index
  !
  !     * Timing parameters
  ! NOTE: Default values provided below could be changed at driving model initilization,
  !       based on the "pam_step_factor" provided in the input namelist.
  !
  ! integer :: icfrq   = 12 !< Number of time steps between calls of activation code
  integer :: icfrq   = 1  !< Number of time steps between calls of activation code
  integer :: nstpavg = 1  !< Number of time steps in averaging time period
  integer :: pamfq   = 1  !< PAM time step factor relative to the driving model
  !
  !     * extra output.
  !
  integer, parameter :: isdnum  = 22 !<
  integer, parameter :: isdiag  = 22 !<
  !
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
  character(len = 20), parameter :: hetv_activity_method = 'KM' ! or 'Pitzer'
  
end module compar
