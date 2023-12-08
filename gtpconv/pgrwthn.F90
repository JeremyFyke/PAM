!>  \file
!! \subsection ssec_details Details
!! It is assumed that
!! sufficient ammonia is available to form (NH4)2S04 particles
!! once the particles are produced by nucleation. Although the
!! patricles intially contain water they are injected as dry
!! particles at the lower boundary of the size spectrum. Tabulated
!! results are used in order to reduce numerical overheads.
!> \file
!> \brief Particle growth for particle number.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine pgrwthn (tnum,resn,i0l,i0r,dp0l,dp0r,dp0s, &
                          pn0,ilga,leva,isec)
  !
  use sdparm, only : ytiny
  use fpdef,  only : r8
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(in) :: isec !< Number of separate aerosol tracers
  real, intent(out), dimension(ilga,leva,isec) :: tnum !< Number size distribution
  real, intent(inout), dimension(ilga,leva) :: resn !< Number residuum from numerical truncation in growth
  !                                                       !< calculations (KG/KG), ext. mixture
  real, intent(in), dimension(ilga,leva,isec) :: pn0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$)
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp0l !< Particle diameter
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp0r !< Particle diameter
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp0s !< Particle diameter
  integer, intent(in), dimension(ilga,leva,isec) :: i0l !< Left-hand side part of the modified section
  integer, intent(in), dimension(ilga,leva,isec) :: i0r !< Right-hand side part of the modified section
  !
  !     internal work variables
  !
  integer :: il !<
  integer :: is !<
  integer :: isi !<
  integer :: l !<
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  tnum=0.
  !
  !-----------------------------------------------------------------------
  !     calculate number and mass in each section.
  !
  do isi=1,isec
    do l=1,leva
      do il=1,ilga
        !
        !        calculate contribution in each section from the left-hand
        !        side part of the modified section.
        !
        is=i0l(il,l,isi)
        if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny &
            ) then
          !
          !          number size distribution from n(phi(t))=n(phi(t=0))
          !
          tnum(il,l,is)=tnum(il,l,is)+pn0(il,l,isi)*dp0l(il,l,isi)
        end if
        !
        !         calculate contribution in each section from the right-hand
        !         side part of the modified section.
        !
        is=i0r(il,l,isi)
        if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny &
            .and. i0l(il,l,isi) /= is) then
          !
          !          number size distribution from n(phi(t))=n(phi(t=0))
          !
          tnum(il,l,is)=tnum(il,l,is)+pn0(il,l,isi)*dp0r(il,l,isi)
        end if
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     residuum due to particles growing to sizes smaller or larger than
  !     the size range cutoffs.
  !
  do isi=1,isec
    do l=1,leva
      do il=1,ilga
        if ( (i0r(il,l,isi) == (isec+1) .or. i0l(il,l,isi) == 0) &
            .and. pn0(il,l,isi) > ytiny) then
          !
          !        number size distribution from n(phi(t))=n(phi(t=0))
          !
          resn(il,l)=resn(il,l)+pn0(il,l,isi)*dp0s(il,l,isi)
        end if
      end do
    end do
  end do
  !
end subroutine pgrwthn
!> \file
