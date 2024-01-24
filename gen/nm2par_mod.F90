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

subroutine nm2par0 (pin0,piphi0,pipsi,piphis0,pidphi0,piddn,pinum,pimas,pifrcs, &
                       ilga,leva, &
                       pen0,pephi0,pepsi,pephis0,pedphi0,penum,pemas,peddn, &
                       cnr,cmr,rsn1,rsm1,vrn1,vrm1, &
                       rsn2,rsm2,vrn2,vrm2,vitrm,kxtra)
  !
  use sdparm, only : isaext,isaint,kint,kints,kpext,kpint,pedphis,peismax, &
                         peismin,pephiss,pidphis,piismax,piismin,piphiss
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
  real, intent(in),  dimension(ilga,leva,isaint) :: pidphi0 !< Section size parameter for internally mixed aerosol
  real, intent(in),  dimension(ilga,leva,isaint) :: piphis0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of
  !< the size sections for internally mixed aerosol
  real, intent(out), dimension(ilga,leva,isaint,kints) :: pifrcs !< Aerosol (dry) mass fraction of salts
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
  if (isaint > 0) then
    call sddens(piddn,pifrcs,ilga,leva)
  end if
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

!> \brief Calculation of salt and compound mass fractions for internally mixed aerosol.
!!
!! @author K. von Salzen
!
subroutine saltcmp(pifrcs,pifrc,ilga,leva,xifrc)
  !
  use sdparm, only : isaint,kint,kints,wso4,wnh4,wslt,ysmall,ylarge,yna, &
                     iinnh4,iinso4,isintnh4,isintso4,kintso4,kintno3,kintnh4, &
                     pislti,rngsltmax,rngsltstart,rngsltend,pinmol,pispc,aintf
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  real, intent(out), dimension(ilga,leva,isaint,kints) :: pifrcs !< Aerosol (dry) mass fraction of salts
  !< for internally mixed aerosol
  real, intent(out), dimension(ilga,leva,isaint), optional :: xifrc !<
  !
  !     internal work variables
  !
  real, dimension(ilga,leva,isaint) :: tifrc !<
  real, dimension(ilga,leva) :: wgt !<
  real, dimension(ilga,leva) :: rngbnd !<
  integer :: kx
  integer :: ky
  integer :: is
  !
  !     * molar ratio of ammonium over sulfur
  !
  tifrc=0.
  if (kintnh4 > 0) then
    do is=1,isintnh4
      tifrc(:,:,iinnh4(is))=pifrc(:,:,iinnh4(is),kintnh4)/wnh4
    end do
  else 
    do is=1,isintso4
      tifrc(:,:,is)=2.*pifrc(:,:,iinso4(is),kintso4)/wso4
    end do
  end if
  if (kintso4 > 0) then
     do is=1,isintso4
       where ( pifrc(:,:,is,kintso4) > ysmall )
         tifrc(:,:,is)=tifrc(:,:,is)/(pifrc(:,:,iinso4(is),kintso4)/wso4)
       elsewhere
         tifrc(:,:,is)=ylarge
       end where
    end do
  end if
  !
  !     * mass fractions of sulfur compounds
  !
  ! tifrc > 2: ammonia rich conditions, 2NH3 + H2SO4 -> (NH4)2SO4 -> 2NH4+ + SO4=
  ! 1.5 < tifrc <= 2: sulfate rich conditions, 3NH3 + 2H2SO4 -> (NH4)3H(SO4)2 -> 3NH4+ + H+ + 2SO4= 
  !                                            and 2NH3 + H2SO4 -> (NH4)2SO4 -> 2NH4+ + SO4=
  ! 1 < tifrc <= 1.5: sulfate very rich conditions, NH3 + H2SO4 -> (NH4)HSO4 -> NH4+ + HSO4- 
  !                                            and 3NH3 + 2H2SO4 -> (NH4)3H(SO4)2 -> 3NH4+ + H+ + 2SO4=
  ! 0 < tifrc <= 1: ammonium depleted conditions, H2SO4 -> H2SO4
  !                                            and NH3 + H2SO4 -> (NH4)HSO4 -> NH4+ + HSO4-
  ! the molar concentration fraction of the compound is derived from the key aerosol (advected) 
  ! species molar concentration fraction by weighting these (0 <= wgt <= 1). For species not 
  ! undergoing any chemical transformation, no weighting is performed (wgt=1).
  !
  pifrcs=0.
  do kx=1,kints
    ky = pislti(kx)
    do is=1,isaint
      where ( tifrc(:,:,is) < rngsltmax(ky) )
        rngbnd = rngsltstart(ky)
      elsewhere
        rngbnd = rngsltend(ky)
      end where
      where ( abs(abs(rngbnd)-ylarge) < ysmall )
        wgt = 1.
      elsewhere ( (tifrc(:,:,is) < rngsltstart(ky)) .or. (tifrc(:,:,is) > rngsltend(ky)))
        wgt = 0.
      elsewhere
        wgt = max(abs(tifrc(:,:,is)-rngbnd)/abs(rngsltmax(ky)-rngbnd),0.)
      end where
      pifrcs(:,:,is,kx) = wgt * pifrc(:,:,is,pispc(kx)) * wslt(ky) &
                        / (aintf%tp(pispc(kx))%molw * real(pinmol(ky)))
    end do
  end do
  
  if (present(xifrc)) then
    where ( abs(abs(tifrc)-ylarge) < ysmall )
      xifrc = yna
    elsewhere
      xifrc = tifrc
    endwhere
  end if
  !
  return
end subroutine saltcmp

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

end module nm2par
