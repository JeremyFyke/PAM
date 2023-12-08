!! \subsection ssec_details Details
!! It is assumed that sections initially have the same size and that
!! growth leads to a an equal or smaller width of each section.
!! the subroutine treats growth in particle size space based on
!! a Lagrangian approach.
!> \file
!> \brief Particle growth from condensation of aerosol mass with an
!>       associated change in particle radius R -> R+C/R.
!!
!! @author K. von Salzen
!
!----------------------------------------------------------------------
subroutine pgrwthm (tmas,resm,dmas,frc,i0l,i0r, &
                          dp0l,dp1l,dp2l,dp3l,dm1l,dm2l,dm3l, &
                          dp0r,dp1r,dp2r,dp3r,dm1r,dm2r,dm3r, &
                          dp0s,dp1s,dp2s,dp3s,dm1s,dm2s,dm3s, &
                          cgr1,cgr2,sclm,pn0,drydn,ilga,leva,isec)
  !
  use sdparm, only : ycnst,ytiny,kint
  use fpdef,  only : r8
  !
  implicit none
  !
  real, intent(inout), dimension(ilga,leva,kint) :: resm !< Mass residuum from numerical truncation in growth calculations
  real(r8), intent(out), dimension(ilga,leva,isec,kint) :: tmas !< Mass size distribution
  real(r8), intent(out), dimension(ilga,leva,isec,kint) :: dmas !< Mass size distribution change due to condensation/evaporation
  real(r8), intent(in), dimension(ilga,leva,isec,kint) :: cgr1 !< First growth rate parameter
  real(r8), intent(in), dimension(ilga,leva,isec,kint) :: cgr2 !< Second growth rate parameter
  real, intent(in), dimension(ilga,leva,isec,kint) :: frc !< Aerosol species mass fraction
  real, intent(in), dimension(ilga,leva,isec,kint) :: sclm !< 
  real, intent(in), dimension(ilga,leva,isec) :: pn0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$)
  real, intent(in), dimension(ilga,leva,isec) :: drydn !< Density of dry aerosol particle \f$[kg/m^3]\f$
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp0l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp1l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp2l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp3l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm1l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm2l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm3l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp0r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp1r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp2r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp3r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm1r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm2r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm3r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp0s !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp1s !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp2s !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp3s !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm1s !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm2s !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dm3s !<
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(in) :: isec !< Number of aerosol size sections
  integer, intent(in), dimension(ilga,leva,isec) :: i0l !< Left-hand side part of the modified section
  integer, intent(in), dimension(ilga,leva,isec) :: i0r !< Right-hand side part of the modified section
  !
  !    internal work variables
  !
  real(r8), dimension(ilga,leva,isec,kint) :: dmasl !<
  real(r8), dimension(ilga,leva,isec,kint) :: dmasr !<
  real(r8), dimension(ilga,leva,isec,kint) :: dmass !<
  real(r8) :: c0 !<
  real(r8) :: c1 !<
  real(r8) :: c2 !<
  real(r8) :: tp1l !<
  real(r8) :: tp2l !<
  real(r8) :: tp3l !<
  real(r8) :: tp1r !<
  real(r8) :: tp2r !<
  real(r8) :: tp3r !<
  real(r8) :: tp1s !<
  real(r8) :: tp2s !<
  real(r8) :: tp3s !<
  integer :: il !<
  integer :: is !<
  integer :: isi !<
  integer :: l !<
  integer :: ns !<
  real :: ct !<
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  resm=0.
  tmas=0.
  dmas=0.
  dmasl=0.
  dmasr=0.
  dmass=0.
  !
  !-----------------------------------------------------------------------
  !     calculate number and mass in each section.
  !
  do ns=1,kint
    do isi=1,isec
      do l=1,leva
        do il=1,ilga
          !
          !      calculate contribution in each section from the left-hand
          !      side part of the modified section.
          !
          is=i0l(il,l,isi)
          if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny ) then
            !
            !        mass size distribution from
            !        m(phi(t))=f*(r(t=0)+c/r(t=0))**3*n(phi(t=0))
            !
            ct=pn0(il,l,isi)*drydn(il,l,isi)*ycnst
            c0=ct*frc(il,l,isi,ns)
            c1=cgr1(il,l,isi,ns)
            c2=cgr2(il,l,isi,ns)
            tp1l=dp1l(il,l,isi)
            tp2l=dp2l(il,l,isi)
            tp3l=dp3l(il,l,isi)
            tmas(il,l,is,ns)=tmas(il,l,is,ns)+c0*tp3l
            dmas(il,l,is,ns)=dmas(il,l,is,ns)+ct*3._r8*(tp2l*c2+tp1l*c1)
            dmasl(il,l,isi,ns)=dmasl(il,l,isi,ns)+ct*3._r8*(tp2l*c2+tp1l*c1)
          end if
          !
          !        calculate contribution in each section from the right-hand
          !        side part of the modified section.
          !
          is=i0r(il,l,isi)
          if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny .and. i0l(il,l,isi) /= is) then
            !
            !        mass size distribution from
            !        m(phi(t))=f*(r(t=0)+c/r(t=0))**3*n(phi(t=0))
            !
            ct=pn0(il,l,isi)*drydn(il,l,isi)*ycnst
            c0=ct*frc(il,l,isi,ns)
            c1=cgr1(il,l,isi,ns)
            c2=cgr2(il,l,isi,ns)
            tp1r=dp1r(il,l,isi)
            tp2r=dp2r(il,l,isi)
            tp3r=dp3r(il,l,isi)
            tmas(il,l,is,ns)=tmas(il,l,is,ns)+c0*tp3r
            dmas(il,l,is,ns)=dmas(il,l,is,ns)+ct*3._r8*(tp2r*c2+tp1r*c1)
            dmasr(il,l,isi,ns)=dmasr(il,l,isi,ns)+ct*3._r8*(tp2r*c2+tp1r*c1)
          end if
        end do
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     residuum due to particles growing to sizes smaller or larger than
  !     the size range cutoffs.
  !
  do ns=1,kint
    do isi=1,isec
      do l=1,leva
        do il=1,ilga
          if ( (i0r(il,l,isi) == (isec+1) .or. i0l(il,l,isi) == 0) .and. pn0(il,l,isi) > ytiny) then
            !
            !        mass size distribution from
            !        m(phi(t))=f*(r(t=0)+c/r(t=0))**3*n(phi(t=0))
            !
            ct=pn0(il,l,isi)*drydn(il,l,isi)*ycnst
            c0=ct*frc(il,l,isi,ns)
            c1=cgr1(il,l,isi,ns)
            c2=cgr2(il,l,isi,ns)
            tp1s=dp1s(il,l,isi)
            tp2s=dp2s(il,l,isi)
            tp3s=dp3s(il,l,isi)
            resm(il,l,ns)=resm(il,l,ns)+c0*tp3s
!!            dmas(il,l,isec,ns)=dmas(il,l,isec,ns)+ct*3._r8*(tp2s*c2+tp1s*c1)
            dmass(il,l,isi,ns)=dmass(il,l,isi,ns)+ct*3._r8*(tp2s*c2+tp1s*c1)
          end if
        end do
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     calculate number and mass in each section.
  !
  do ns=1,kint
    do isi=1,isec
      do l=1,leva
        do il=1,ilga
          !
          !      calculate contribution in each section from the left-hand
          !      side part of the modified section.
          !
          is=i0l(il,l,isi)
          if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny ) then
            !
            !        mass size distribution from
            !        m(phi(t))=f*(r(t=0)+c/r(t=0))**3*n(phi(t=0))
            !
            tmas(il,l,is,ns)=tmas(il,l,is,ns)+dmasl(il,l,isi,ns)*sclm(il,l,is,ns)
!            tmas(il,l,is,ns)=tmas(il,l,is,ns)+dmasl(il,l,isi,ns)
          end if
          !
          !        calculate contribution in each section from the right-hand
          !        side part of the modified section.
          !
          is=i0r(il,l,isi)
          if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny .and. i0l(il,l,isi) /= is) then
            !
            !        mass size distribution from
            !        m(phi(t))=f*(r(t=0)+c/r(t=0))**3*n(phi(t=0))
            !
            tmas(il,l,is,ns)=tmas(il,l,is,ns)+dmasr(il,l,isi,ns)*sclm(il,l,is,ns)
!            tmas(il,l,is,ns)=tmas(il,l,is,ns)+dmasr(il,l,isi,ns)
            !*,'b,is,isi,ns,tmas,scl=',is,isi,ns,tmas(il,l,is,ns),sclm(il,l,is,ns)
          end if
        end do
      end do
    end do
  end do
!  tmas=max(tmas,0.)
  !
  !-----------------------------------------------------------------------
  !     residuum due to particles growing to sizes smaller or larger than
  !     the size range cutoffs.
  !
  do ns=1,kint
    do isi=1,isec
      do l=1,leva
        do il=1,ilga
          if ( (i0r(il,l,isi) == (isec+1) .or. i0l(il,l,isi) == 0) .and. pn0(il,l,isi) > ytiny) then
            !
            !        mass size distribution from
            !        m(phi(t))=f*(r(t=0)+c/r(t=0))**3*n(phi(t=0))
            !
            resm(il,l,ns)=resm(il,l,ns)+dmass(il,l,isi,ns)*sclm(il,l,isec,ns)
!            resm(il,l,ns)=resm(il,l,ns)+dmass(il,l,isi,ns)
          end if
        end do
      end do
    end do
  end do
  !
end subroutine pgrwthm
!> \file