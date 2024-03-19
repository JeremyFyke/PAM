subroutine gasdiff(diffg,frp,t,p,leva,ilga,ngasgp)
  !
  use fpdef,  only : r8
  use sdparm, only : mh2so4,mhno3,mnh3,msoap,wh2so4,whno3,wnh3,wsoap,avo,ypi
  use sdphys, only: rgasm
  !
  implicit none
  !
  integer, intent(in) :: leva, ilga, ngasgp
  real, intent(in), dimension(ilga,leva) :: t !<
  real, intent(in), dimension(ilga,leva) :: p !<
  real(r8), intent(out), dimension(ilga,leva,ngasgp) :: diffg !<
  real, intent(out), dimension(ilga,leva,ngasgp) :: frp !<
  real, dimension(ngasgp) :: diffg0 !<
  real, dimension(ngasgp) :: wx !<
  real, dimension(ilga,leva) :: airden !<
  integer :: n
  real :: diam
  real, parameter :: tref = 296.         ! reference temperature for diffusivities
  real, parameter :: torr2pa = 133.322   ! conversion factor for Torr -> Pa
  real, parameter :: cmc2m2 = 1.E-04     ! conversion factor for cm**2 to m**2
  real, parameter :: radair = 1.2E-10    ! collision radius of air (m)
  real, parameter :: radx = 1.5E-10      ! collision radius of the gas (m)
  real, parameter :: wa = 28.8E-03       ! molecular weight of air (kg/mol)
  !
  ! gas diffusivities (Torr cm**2/sec) at 296 K (Tang et al., 2014)
  !
  diffg0(mh2so4) = 74.
  diffg0(mhno3) = 87.
  diffg0(mnh3) = 176.
  diffg0(msoap) = 100.
  !
  ! molecular weights (kg/mol)
  !
  wx(mh2so4) = wh2so4
  wx(mhno3) = whno3
  wx(mnh3) = wnh3
  wx(msoap) = wsoap
  !
  ! gas diffusivity at ambient conditions (Tang et al., Fuller method)
  !
  do n=1,ngasgp
    diffg(:,:,n) = diffg0(n) * cmc2m2 * torr2pa * ((t(:,:)/tref)**1.75)/p(:,:)
  end do
  !
  ! air density (molec/m**3)
  !
  airden = (p * avo) / (rgasm * t)
  !
  ! collision diameter for gas X with air molecules
  !
  diam = radx + radair
  !
  ! Mean free path for gas X in air (Seinfeld and Pandis)
  !
  do n=1,ngasgp
    frp(:,:,n) = 1. /(ypi * sqrt(1. + wx(n)/wa) * airden(:,:) * diam**2)
  end do
  !
end subroutine gasdiff