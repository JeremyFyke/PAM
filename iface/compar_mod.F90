!>    \file
!>    \brief Initial timing and aerosol information
!
!-----------------------------------------------------------------------
module compar
  !
  implicit none
  !
  !    * basic timing parameters.
  !
        integer, parameter :: pamfq   = 1          !< run all of pam every pamfq time steps
        integer, parameter :: iavgprd = 24/pamfq   !< number of time steps in averaging time period
        integer, parameter :: iupdatp = 12/pamfq   !< number of time steps between updates of averaged results
        integer, parameter :: icfrq   = 12/pamfq   !< number of time steps between calls of activation code
  !
  !     * basic aerosol parameters.
  !
        integer, parameter :: kextt   =  4   !< number of externally mixed species
        integer, parameter :: kintt   =  3   !< number of internally mixed species
        integer, parameter :: isaintt =  3   !< internally mixed section index
        integer, parameter :: nrmfld  =  2   !< maximum number of fields for averaging of results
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
