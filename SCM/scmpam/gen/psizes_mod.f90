module psizes
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     basic array dimensions.
  !
  !     history:
  !     --------
  !     * feb 10/2010 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  implicit none
  !
  !-----------------------------------------------------------------------
  !     * number of grid points in horizontal direction
  integer :: ilg !<
  !     * vertical levels in driving atmospheric model.
  integer :: ilev !<
  integer :: levs !<
  !     * tracers
  integer :: ntrac   ! number of all tracers
  integer :: ntracp  ! number of aerosol tracers
  !     * number of distinct canopy types in class
  integer, parameter :: ican = 4 !<
  !
end module psizes
