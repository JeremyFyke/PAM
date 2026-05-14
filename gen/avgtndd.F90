!> \file
!> \brief Time-averaged tendencies for aerosol diagnostic sources/sinks.
!>       Instantaneously calculated tendencies are averaged and saved.
!>       Results are subsequently scaled to allow updates to PAM tracers
!>       on a per-time-step basis.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine avgtndd(dadt,pgvb,pgcb,pgmb, &
                         kount,ilga,leva)
  !
  use sdparm, only : yna,ytiny
  use compar, only : icfrq
  !
  implicit none
  !
  integer, parameter :: nrmfld  =  2 !< Maximum number of fields for averaging of results
  integer, parameter :: iavgprd = 24 !< Number of time steps in averaging time period
  integer, parameter :: iupdatp = 12 !< Number of time steps between updates of averaged results

  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(in) :: kount !< Time step number
  real, intent(inout), dimension(ilga,leva) :: dadt !< (NH4)2SO4 mass nucleation rate \f$[kg/kg/sec]\f$
  real, intent(inout), dimension(ilga,leva) :: pgvb !< PLA internal array
  real, intent(inout), dimension(ilga,leva,nrmfld) :: pgmb !< PLA internal array
  integer, intent(inout), dimension(ilga,leva,nrmfld) :: pgcb !< PLA internal array
  !
  !     internal work variables
  !
  real, dimension(ilga,leva) :: pgvm !<
  real, dimension(ilga,leva,nrmfld) :: pgmm !<
  integer, dimension(ilga,leva,nrmfld) :: pgcm !<
  integer :: nrmfldl !<
  integer :: ind !<
  integer :: ioff !<
  !
  !-----------------------------------------------------------------------
  !
  if (mod(kount,icfrq) /= 0) then
    dadt=yna
  end if
  !
  !     * retrieve mean and accumulated result and counter from
  !     * previous time step.
  !
  pgvm=pgvb
  pgcm=pgcb
  pgmm=pgmb
  !
  !     * loop over all fields involved in calculation of running
  !     * mean results.
  !
  nrmfldl=ceiling(real(iavgprd)/real(iupdatp))
  do ind=1,nrmfldl
    ioff=(kount+iavgprd-1)-(ind-1)*iupdatp
    if (ioff >= 1 .and. mod(ioff,iavgprd)==0) then
      !
      !         * running mean tendencies.
      !
      where (pgcm(:,:,ind) > 0)
        pgvm(:,:)=pgmm(:,:,ind)/real(pgcm(:,:,ind))
      else where
        pgvm(:,:)=yna
      end where
      !
      !         * reset accumulated result and counter.
      !
      pgmm(:,:,ind)=0.
      pgcm(:,:,ind)=0
    end if
    !
    !       * accumulate instantaneous result and advance counter.
    !
    where (abs(dadt(:,:)-yna) > ytiny)
      pgmm(:,:,ind)=pgmm(:,:,ind)+dadt(:,:)
      pgcm(:,:,ind)=pgcm(:,:,ind)+1
    end where
  end do
  !
  !     * save mean and accumulated results and counter.
  !
  pgvb=pgvm
  pgcb=pgcm
  pgmb=pgmm
  !
  !     * restore tendencies to mean values.
  !
  dadt=pgvm
  !
end subroutine avgtndd
