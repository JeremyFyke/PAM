!> \file
!> \brief Analyzes the location of clouds.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine cloc(klclc,ilgatt,zclf,clwc,zcthr,ilga,leva)
  !
  use sdparm, only : ysmall
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(out) :: ilgatt !<
  logical, intent(out), dimension(ilga,leva) :: klclc !<
  real, intent(in), dimension(ilga,leva) :: zclf !< Cloud fraction
  real, intent(in), dimension(ilga,leva) :: clwc !< Cloud liquid water content
  real, intent(in) :: zcthr !< Fraction threshold (parameter)
  !
  !     internal work variables
  !
  integer :: il !<
  integer :: l !<
  !
  !     * parameters.
  !
  logical :: kcld !<
  !
  !
  !-----------------------------------------------------------------------
  !     * cloud mask.
  !
  do l=1,leva
    do il=1,ilga
      if ( (1.-zclf(il,l)) < zcthr .and. clwc(il,l) > ysmall) then
        klclc(il,l)=.true.
      else
        klclc(il,l)=.false.
      end if
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !       * determine total number of cloud layers.
  !
  ilgatt=0
  do il=1,ilga
    kcld=.false.
    if (klclc(il,leva) ) then
      kcld=.true.
      ilgatt=ilgatt+1
    end if
    do l=leva,2,-1
      if ( (.not. kcld) .and. klclc(il,l-1) ) then
        kcld=.true.
        ilgatt=ilgatt+1
      else if (kcld .and. (.not. klclc(il,l-1)) ) then
        kcld=.false.
      end if
    end do
  end do
  !
  return
end subroutine cloc
