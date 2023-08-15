!> \file
!> \brief Transformation of number and mass to PLA parameters, including
!>       calculation of aerosol density for internally mixed aerosol and
!>       mass and number corrections, if necessary.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
module nm2par

contains

subroutine nm2par0 (pin0,piphi0,pipsi,piphis0,pidphi0,piddn,pinum,pimas,pifrc, &
                       ilga,leva, &
                       pen0,pephi0,pepsi,pephis0,pedphi0,penum,pemas,peddn, &
                       cnr,cmr,rsn1,rsm1,vrn1,vrm1, &
                       rsn2,rsm2,vrn2,vrm2,vitrm,kxtra)
  !
  use sdparm, only : isaext,isaint,kint,kpext,kpint,pedphis,peismax, &
                         peismin,pephiss,pext,pidphis,piismax,piismin,piphiss
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(inout), dimension(ilga,leva,isaint) :: pimas !< Aerosol (dry) mass concentration for internally mixed
  !< aerosol \f$[kg/kg]\f$
  real, intent(inout), dimension(ilga,leva,isaint) :: pinum !< Aerosol number concentration for internally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(out), dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
  !< amplitude) int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
  !< width), int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
  !< mode size) int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: piddn !< (Dry) density for internally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  real, intent(in),  dimension(ilga,leva,isaint) :: pidphi0 !< Section size parameter for internally mixed aerosol
  real, intent(in),  dimension(ilga,leva,isaint) :: piphis0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of
  !< the size sections for internally mixed aerosol
  real, intent(in),    optional, dimension(ilga,leva,isaext) :: peddn !< (Dry) density for externally mixed aerosol particles
  !< \f$[kg/m^3]\f$    optional,
  real, intent(inout), optional, dimension(ilga,leva,isaext) :: pemas !< Aerosol (dry) mass concentration for externally mixed
  !< aerosol \f$[kg/kg]optional, \f$
  real, intent(inout), optional, dimension(ilga,leva,isaext) :: penum !< Aerosol number concentration for externally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(out), optional, dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
  !< amplitude) ext. optional, mixture
  real, intent(out), optional, dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
  !< width), ext. mixoptional, ture
  real, intent(out), optional, dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
  !< mode size) ext. optional, mixture
  real, intent(in),  optional, dimension(ilga,leva,isaext) :: pedphi0 !< Section size parameter for externally mixed aerosol
  real, intent(in),  optional, dimension(ilga,leva,isaext) :: pephis0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of
  !< the size sections for externally mixed aerosol
  ! Optional Diagnostics
  real, intent(inout), optional, dimension(ilga,leva) :: cnr !< Corrected number
  real, intent(inout), optional, dimension(ilga,leva) :: cmr !< Corrected mass
  real, intent(inout), optional, dimension(ilga,leva) :: rsn1 !< PLA numerical diagnostic array (number residuum 1)
  real, intent(inout), optional, dimension(ilga,leva) :: rsm1 !< PLA numerical diagnostic array (mass residuum 1)
  real, intent(inout), optional, dimension(ilga,leva) :: rsn2 !< PLA numerical diagnostic array (number residuum 2)
  real, intent(inout), optional, dimension(ilga,leva) :: rsm2 !< PLA numerical diagnostic array (mass residuum 2)
  real, intent(inout), optional, dimension(ilga) :: vrn1 !< PLA numerical diagnostic array (vertically integrated number residuum 1)
  real, intent(inout), optional, dimension(ilga) :: vrm1 !< PLA numerical diagnostic array (vertically integrated mass residuum 1)
  real, intent(inout), optional, dimension(ilga) :: vrn2 !< PLA numerical diagnostic array (vertically integrated number residuum 2)
  real, intent(inout), optional, dimension(ilga) :: vrm2 !< PLA numerical diagnostic array (vertically integrated mass residuum 2)
  real, intent(in),    optional, dimension(ilga,leva) :: vitrm !< Pressure in \f$kg/m^2\f$
  logical, intent(in), optional :: kxtra
  !
  !     internal work variables
  !
  integer :: l
  real, dimension(ilga,leva) :: corn !<
  real, dimension(ilga,leva) :: corm !<
  real, dimension(ilga,leva) :: resn !<
  real, dimension(ilga,leva) :: resm !<
  real, dimension(ilga,leva) :: cornt !<
  real, dimension(ilga,leva) :: cormt !<
  real, dimension(ilga,leva) :: resnt !<
  real, dimension(ilga,leva) :: resmt !<
  !
  !-----------------------------------------------------------------------
  !     * update dry particle density (internally mixed aerosol).
  !
  if (isaint > 0) call sddens(piddn,pifrc,ilga,leva)
  !
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  corn=0.
  corm=0.
  resn=0.
  resm=0.
  !
  !-----------------------------------------------------------------------
  !     * aerosol number and mass adjustments.
  !
  if (isaext > 0 .and. present(pemas)) then
    call cornmi(resmt,resnt,cormt,cornt,penum,pemas,peddn, &
                    peismin,peismax,pephiss,pedphis,ilga,leva,isaext)
    corn=corn+cornt
    corm=corm+cormt
    resn=resn+resnt
    resm=resm+resmt
  end if
  if (isaint > 0) then
    call cornmi(resmt,resnt,cormt,cornt,pinum,pimas,piddn, &
                    piismin,piismax,piphiss,pidphis,ilga,leva,isaint)
    corn=corn+cornt
    corm=corm+cormt
    resn=resn+resnt
    resm=resm+resmt
  end if
  !
  !     * update basic pla parameters.
  !
  if (isaext > 0 .and. present(pemas)) then
    call nm2pla(pen0,pephi0,pepsi,resn,resm,penum,pemas, &
                    peddn,pephiss,pedphis,pephis0,pedphi0, &
                    ilga,leva,isaext,kpext)
  end if
  if (isaint > 0) then
    call nm2pla(pin0,piphi0,pipsi,resn,resm,pinum,pimas, &
                    piddn,piphiss,pidphis,piphis0,pidphi0, &
                    ilga,leva,isaint,kpint)
  end if
  !
  !     * diagnose number and mass correction terms.
  !
  if (present(kxtra)) then
    if (kxtra) then
      cnr=cnr+corn
      cmr=cmr+corm
      rsn1=rsn1+resn
      rsm1=rsm1+resm
      rsn2=rsn2+resn
      rsm2=rsm2+resm
      do l=1,leva
        vrn1(:)=vrn1(:)+vitrm(:,l)*resn(:,l)
        vrm1(:)=vrm1(:)+vitrm(:,l)*resm(:,l)
        vrn2(:)=vrn2(:)+vitrm(:,l)*resn(:,l)
        vrm2(:)=vrm2(:)+vitrm(:,l)*resm(:,l)
      end do
    end if
  end if
  !
end subroutine nm2par0

end module nm2par
