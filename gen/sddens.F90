!> \file
!> \brief Calculation of dry aerosol density for internally mixed aerosol.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine sddens(piddn,pifrcs,ilga,leva,piddns)
  !
  use sdparm, only : isaint,kint,kints,sintf,yna,pislti,pispc,densslt
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in), dimension(ilga,leva,isaint,kints) :: pifrcs !< Aerosol (dry) mass fraction of salts
  !< for internally mixed aerosol
  real, intent(out), dimension(ilga,leva,isaint) :: piddn !< (Dry) density for internally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva,isaint,kint), optional :: piddns !< (Dry) density for internally mixed aerosol particle species
  !< \f$[kg/m^3]\f$
  !
  !     internal work variables
  !
  integer :: is !<
  integer :: kx !<
  integer :: ky !<
  integer :: isi !<
  real, dimension(ilga,leva,isaint) :: dm0 !<
  real, dimension(ilga,leva,isaint) :: dv0 !<
  real, dimension(ilga,leva,isaint,kint) :: dm0s !<
  real, dimension(ilga,leva,isaint,kint) :: dv0s !<
  !
  !-----------------------------------------------------------------------
  !
  dm0=0.
  dv0=0.
  dm0s=0.
  dv0s=0.
  !
  !       * aerosol masses and volumes in each section.
  !
  do is=1,isaint
    do kx=1,kints
      ky=pispc(kx)
      isi=sintf%isaer(is)%isi
      dm0(:,:,is)=dm0(:,:,is)+pifrcs(:,:,isi,kx)
      dv0(:,:,is)=dv0(:,:,is)+pifrcs(:,:,isi,kx)/densslt(pislti(kx))
      dm0s(:,:,is,ky)=dm0s(:,:,is,ky)+pifrcs(:,:,isi,kx)
      dv0s(:,:,is,ky)=dv0s(:,:,is,ky)+pifrcs(:,:,isi,kx)/densslt(pislti(kx))
    end do
  end do
  piddn=yna
  where (2+abs(exponent(dm0) - exponent(dv0)) &
      < maxexponent(dm0) .and. dv0/=0. )
    piddn=dm0/dv0
  end where
  !
  if (present(piddns)) then
    piddns=yna
    where (2+abs(exponent(dm0s) - exponent(dv0s)) &
        < maxexponent(dm0s) .and. dv0s/=0. )
      piddns=dm0s/dv0s
    end where
  end if
  !
  return
end subroutine sddens
