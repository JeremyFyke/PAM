!> \file
!> \brief Analyzes the depth of clouds and generates
!> \brief uniform supersaturation profile in the clouds.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine cshpe(lb,lt,l0,ilgat,klclc,ilgatt,sv,yna,ilga,leva)
  !
  use sdparm, only : ytiny
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(in) :: ilgatt !<
  real, intent(in) :: yna !<
  integer, intent(out), dimension(ilgatt) :: ilgat !<
  integer, intent(out), dimension(ilgatt) :: lb !<
  integer, intent(out), dimension(ilgatt) :: lt !<
  integer, intent(out), dimension(ilgatt) :: l0 !<
  logical, intent(in), dimension(ilga,leva) :: klclc !<
  real, intent(inout), dimension(ilga,leva) :: sv !< Vertical profile of supersaturation
  !
  !     internal work variables
  !
  real, dimension(ilgatt) :: svt !<
  real :: svtt
  integer :: ilgt !<
  integer :: il !<
  integer :: ilo !<
  integer :: l !<
  logical :: kcld !<
  logical :: kok !<
  !
  !     * parameters.
  !
  integer, parameter :: loffs=1 !<
  !
  !-----------------------------------------------------------------------
  if (ilgatt > 0) then
    !
    ilgt=0
    do il=1,ilga
      kcld=.false.
      !
      !         * detect bottom and top of each cloud layer.
      !
      if (klclc(il,leva) ) then
        kcld=.true.
        ilgt=ilgt+1
        lb(ilgt)=leva
        l0(ilgt)=leva
        ilgat(ilgt)=il
      end if
      do l=leva,2,-1
        if ( (.not. kcld) .and. klclc(il,l-1) ) then
          kcld=.true.
          ilgt=ilgt+1
          lb(ilgt)=l-1
          l0(ilgt)=min(lb(ilgt)+loffs,leva)
          ilgat(ilgt)=il
        else if (kcld .and. (.not. klclc(il,l-1)) ) then
          kcld=.false.
          lt(ilgt)=l
        end if
      end do
      if (kcld .and. klclc(il,1) ) then
        kcld=.false.
        lt(ilgt)=1
      end if
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     * initialization of air and aerosol properties for subcloud layer.
  !
  do il=1,ilgatt
    ilo=ilgat(il)
    svt(il)=sv(ilo,lb(il))
    if ( abs(svt(il)-yna) < ytiny ) then
      kok=.false.
      do l=1,leva
        if ( .not. kok ) then
          svtt=sv(ilo,max(lb(il)-l,1))
          if ( abs(svtt-yna) >= ytiny ) then
            svt(il)=svtt
            kok=.true.
          end if
          svtt=sv(ilo,min(lb(il)+l,leva))
          if ( abs(svtt-yna) >= ytiny ) then
            svt(il)=svtt
            kok=.true.
          end if
        end if 
      end do
    end if
  end do
  do il=1,ilgatt
    ilo=ilgat(il)
    sv(ilo,lt(il):lb(il))=svt(il)
  end do
  !
  return
end subroutine cshpe
