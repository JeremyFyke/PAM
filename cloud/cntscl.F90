!> \file
!> \brief Parameters relevant to droplet growth, i.e. droplet growth time
!>       scale, diffusivity, and thermal conductivity.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine cntscl(tscl,dvp,tkp,wetrb,dvx,tkx,esw,temp,dv,tk, &
                        ilga,leva,isec)
  !
  use sdphys, only : rgasm,rhoh2o,rl,wa,wh2o
  !
  implicit none
  !
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  integer, intent(in) :: isec !<
  real, intent(in), dimension(ilga,leva) :: esw !<
  real, intent(in), dimension(ilga,leva) :: temp !<
  real, intent(in), dimension(ilga,leva) :: dv !<
  real, intent(in), dimension(ilga,leva) :: dvx !<
  real, intent(in), dimension(ilga,leva) :: tk !<
  real, intent(in), dimension(ilga,leva) :: tkx !<
  real, intent(in), dimension(ilga,leva,isec) :: wetrb !<
  real, intent(out), dimension(ilga,leva,isec) :: tscl !<
  real, intent(out), dimension(ilga,leva,isec) :: dvp !<
  real, intent(out), dimension(ilga,leva,isec) :: tkp !<
  !
  real, dimension(ilga,leva) :: term1 !<
  real, dimension(ilga,leva) :: term2 !<
  integer :: is !<
  !
  !-----------------------------------------------------------------------
  do is=1,isec
    !
    !       * modified diffusivity and thermal conductivity.
    !
    !dvp(:,:,is)=dv(:,:)/(1.+dvx(:,:)/wetrb(:,:,is))
    !tkp(:,:,is)=tk(:,:)/(1.+tkx(:,:)/wetrb(:,:,is))
    dvp(:,:,is)=dv(:,:)/(wetrb(:,:,is)/(wetrb(:,:,is)+1.3*8.0E-08) &
                        +dvx(:,:)/wetrb(:,:,is))
    tkp(:,:,is)=tk(:,:)/(wetrb(:,:,is)/(wetrb(:,:,is)+2.16E-07) &
                        +tkx(:,:)/wetrb(:,:,is))
    !
    !       * growth time scale parameter (sv-sp)/(r*dr/dt).
    !
    term1=rhoh2o*rgasm*temp(:,:)/(esw(:,:)*dvp(:,:,is)*wh2o)
    term2=(rl*rhoh2o/(tkp(:,:,is)*temp(:,:))) &
                                         *(rl*wa/(rgasm*temp(:,:))-1.)
    tscl(:,:,is)=term1+term2
  end do
  !
  return
end subroutine cntscl
