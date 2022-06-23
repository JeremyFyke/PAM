!> \file
!> \brief Adjust aerosol size distribution for internally mixed aerosol
!>       in response to complete removal of black carbon.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine extac (pidn,pidm,pidf,dirsmn,dirsn,dirsms, &
                        pimas,pinum,pin0,piphi0,pipsi,piddn,pifrc, &
                        iina,ita,kinta,isinta,ias,ilga,leva, &
                        ierr)
  !
  use sdparm, only : aintf,isaint,kint,pidphis,piphiss,ytiny
  use fpdef,  only : r8
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(out) :: ierr !< Warning code index
  integer, intent(in) :: ias !<
  integer, intent(in) :: isinta !<
  integer, intent(in) :: kinta !<
  real, intent(out), dimension(ilga,leva) :: dirsmn !< Mass residuum for non-(NH4)2SO4 aerosol species from num.
  !< truncation in growth calculations \f$[kg/kg]\f$, Int. mixture
  real, intent(out), dimension(ilga,leva) :: dirsn !< Number residuum from numerical truncation in growth
  !< calculations \f$[kg/kg]\f$, Int. mixture
  real, intent(out), dimension(ilga,leva) :: dirsms !< Mass residuum for (NH4)2SO4 aerosol from num. truncation
  !< in growth calculations \f$[kg/kg]\f$, Int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pidn !< Tracer number concentration
  real, intent(out), dimension(ilga,leva,isaint) :: pidm !< Tracer mass concentratioon
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidf !< Tracer mass fraction
  integer, intent(in), dimension(isinta) :: iina !< Index of aerosol tracers in aerosol mass and number arrays.
  integer, intent(in), dimension(ias) :: ita !< Aerosol tracer index for additional chemical species
  real, intent(in), dimension(ilga,leva,isaint) :: pinum !< Aerosol number concentration for internally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pimas !< !< Aerosol (dry) mass concentration for internally mixed
  !< aerosol \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piddn !< (Dry) density for internally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  integer, parameter :: imodc=2 !<
  !
  !     internal work variables
  !
  real, dimension(ilga,leva,isinta,ias) :: timn !<
  real, dimension(ilga,leva,isinta,ias) :: tifrcn !<
  real, dimension(ilga,leva,isinta) :: tin0 !<
  real, dimension(ilga,leva,isinta) :: tiphi0 !<
  real, dimension(ilga,leva,isinta) :: tipsi !<
  real, dimension(ilga,leva,isinta) :: tiddn !<
  real, dimension(ilga,leva,isinta) :: tifrcs !<
  real, dimension(ilga,leva,isinta) :: ticgr1 !<
  real, dimension(ilga,leva,isinta) :: ticgr2 !<
  real, dimension(ilga,leva,isinta) :: titrm1 !<
  real, dimension(ilga,leva,isinta) :: titrm2 !<
  real(r8), dimension(ilga,leva,isinta) :: tidp0l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp1l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp2l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp3l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp4l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp5l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp6l !<
  real(r8), dimension(ilga,leva,isinta) :: tidm1l !<
  real(r8), dimension(ilga,leva,isinta) :: tidm2l !<
  real(r8), dimension(ilga,leva,isinta) :: tidm3l !<
  real(r8), dimension(ilga,leva,isinta) :: tidp0r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp1r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp2r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp3r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp4r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp5r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp6r !<
  real(r8), dimension(ilga,leva,isinta) :: tidm1r !<
  real(r8), dimension(ilga,leva,isinta) :: tidm2r !<
  real(r8), dimension(ilga,leva,isinta) :: tidm3r !<
  real(r8), dimension(ilga,leva,isinta) :: tidp0s !<
  real(r8), dimension(ilga,leva,isinta) :: tidp1s !<
  real(r8), dimension(ilga,leva,isinta) :: tidp2s !<
  real(r8), dimension(ilga,leva,isinta) :: tidp3s !<
  real(r8), dimension(ilga,leva,isinta) :: tidp4s !<
  real(r8), dimension(ilga,leva,isinta) :: tidp5s !<
  real(r8), dimension(ilga,leva,isinta) :: tidp6s !<
  real(r8), dimension(ilga,leva,isinta) :: tidm1s !<
  real(r8), dimension(ilga,leva,isinta) :: tidm2s !<
  real(r8), dimension(ilga,leva,isinta) :: tidm3s !<
  real(r8), dimension(ilga,leva,isinta) :: timst !<
  real(r8), dimension(ilga,leva,isinta,ias) :: timnt !<
  real, dimension(ilga,leva,isinta) :: tin !<
  real, dimension(ilga,leva,isinta) :: tint !<
  real, dimension(ilga,leva,isinta) :: tim !<
  real, dimension(ilga,leva,isinta) :: timt !<
  real, dimension(ilga,leva,isinta) :: timr !<
  real, dimension(ilga,leva,ias) :: tirsmn !<
  real, dimension(ilga,leva,ias) :: titm1 !<
  real, dimension(ilga,leva,ias) :: titm2 !<
  real, dimension(ilga,leva,isinta+1) :: tidryr !<
  real, dimension(ilga,leva,isinta) :: tidphis !<
  real, dimension(ilga,leva,isinta) :: tiphiss !<
  real, dimension(ilga,leva) :: term1 !<
  real, dimension(ilga,leva) :: term2 !<
  real, dimension(ilga,leva) :: term3 !<
  real, dimension(ilga,leva) :: term4 !<
  integer, dimension(ilga,leva,isinta) :: tii0l !<
  integer, dimension(ilga,leva,isinta) :: tii0r !<
  integer :: il !<
  integer :: is !<
  integer :: it !<
  integer :: l !<
  real :: cfn !<
  real :: cfm !<


  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  if (isaint > 0) then
    pidn=0.
    pidm=0.
    pidf=0.
  end if
  ierr=0
  !
  !-----------------------------------------------------------------------
  !     * temporary aerosol fields for dry and wet particle sizes
  !     * for internally mixed aerosol type.
  !
  do is=1,isinta
    tin    (:,:,is)=pinum  (:,:,iina(is))
    tim    (:,:,is)=pimas  (:,:,iina(is))
    tifrcs (:,:,is)=pifrc  (:,:,iina(is),kinta)
    do it=1,ias
      timn(:,:,is,it)=pimas  (:,:,iina(is)) &
                         *pifrc  (:,:,iina(is),ita(it))
      tifrcn(:,:,is,it)=pifrc(:,:,iina(is),ita(it))
    end do
    tin0   (:,:,is)=pin0   (:,:,iina(is))
    tiphi0 (:,:,is)=piphi0 (:,:,iina(is))
    tipsi  (:,:,is)=pipsi  (:,:,iina(is))
    tiddn  (:,:,is)=piddn  (:,:,iina(is))
    tidphis(:,:,is)=pidphis(iina(is))
    tiphiss(:,:,is)=piphiss(iina(is))
    tidryr (:,:,is)=aintf%dryr(iina(is))%vl
  end do
  timr(:,:,:)=sum(timn,dim=4)
  tidryr(:,:,isinta+1)=aintf%dryr(aintf%tp(kinta)%isce)%vr
  !
  !-----------------------------------------------------------------------
  !     * growth factor from r(t)=r(t=0)*c, with c=cgr1+cgr2*r(t=0),
  !     * for dry particle radius r and time t. it is assumed that
  !     * the relative increase in dry particle radius for each section
  !     * equals (vt/v)**(1/3), where v is the initial total volume of
  !     * the aerosol and vt is the volume after the extraction of the
  !     * aerosol species. here, changes in dry density are not
  !     * accounted for. they will be considered in subsequent
  !     * parameterizations.
  !
  titrm2=1./3.
  if (isinta > 0) then
    !
    !       * aerosol volume concentration fraction.
    !
    titrm1=1.
    where (tim > ytiny)
      titrm1=timr/tim
    end where
    !
    !       * aerosol radius change, limited to particles larger
    !       * than smallest possible particle size.
    !
    ticgr2=0.
    ticgr1=titrm1**titrm2
  end if
  !
  !-----------------------------------------------------------------------
  !     * the following calculations provide the updated size
  !     * distributions for particle number, sulphur aerosol mass,
  !     * and mass of other aerosol species after the volume adjustment.
  !
  dirsn=0.
  dirsms=0.
  dirsmn=0.
  if (isinta > 0) then
    call pgrpar (tidp0l,tidp1l,tidp2l,tidp3l,tidp4l,tidp5l,tidp6l, &
                     tidm1l,tidm2l,tidm3l,tidp0r,tidp1r,tidp2r,tidp3r, &
                     tidp4r,tidp5r,tidp6r,tidm1r,tidm2r,tidm3r,tidp0s, &
                     tidp1s,tidp2s,tidp3s,tidp4s,tidp5s,tidp6s,tidm1s, &
                     tidm2s,tidm3s,tii0l,tii0r,ticgr1,ticgr2,tin0, &
                     tidryr,tiphiss,tidphis,tiphi0,tipsi,ilga,leva, &
                     isinta,ierr,imodc)
    call pgrwth0(tint,dirsn,tii0l,tii0r,tidp0l,tidp0r,tidp0s, &
                     tin0,ilga,leva,isinta)
    call pgrwthc(timst,dirsms,tifrcs,tii0l,tii0r, &
                     tidp3l,tidp4l,tidp5l,tidp6l,tidp3r,tidp4r,tidp5r, &
                     tidp6r,tidp3s,tidp4s,tidp5s,tidp6s, &
                     ticgr1,ticgr2,tin0,tiddn,ilga,leva,isinta)
    if (ias > 0) then
      tirsmn=0.
      call pgrwthn(timnt,tirsmn,tifrcn,tii0l,tii0r,tidp3l,tidp3r, &
                       tidp3s,tin0,tiddn,ilga,leva,ias,isinta)
      dirsmn=sum(tirsmn,dim=3)
    end if
  end if
  !
  !-----------------------------------------------------------------------
  !     * number and mass fixers. this corrects for any truncation
  !     * errors that may have occurred previously. the approach is
  !     * to scale the total number and mass concentrations so that
  !     * truncation errors will be reduced.
  !
  term1=0.
  term2=0.
  term3=0.
  term4=0.
  if (isinta > 0) then
    tint=max(tint,0.)
    timst=max(timst,0._r8)
    term1=term1+sum(timst,dim=3)+dirsms
    term2=term2+sum(tint ,dim=3)+dirsn
    term4=term4+sum(tin  ,dim=3)
    if (ias > 0) then
      titm1=sum(timnt,dim=3)+tirsmn
      titm2=sum(timn ,dim=3)
    end if
  end if
  !
  do l=1,leva
    do il=1,ilga
      !
      !       * correct aerosol number concentration.
      !
      if (2+abs(exponent(term4(il,l)) - exponent(term2(il,l)) ) &
          < maxexponent(term4(il,l)) .and. term2(il,l)/=0. ) then
        cfn=term4(il,l)/term2(il,l)
        if (isinta > 0) tint(il,l,:)=tint(il,l,:)*cfn
      end if
      !
      !       * correct extracted aerosol mass concentration.
      !
      if (2+abs(exponent(term3(il,l)) - exponent(term1(il,l))) &
          < maxexponent(term3(il,l)) .and. term1(il,l)/=0. ) then
        cfm=term3(il,l)/term1(il,l)
        if (isinta > 0) timst(il,l,:)=timst(il,l,:)*cfm
      end if
    end do
  end do
  !
  !     * correct non-extracted aerosol mass concentration.
  !
  if (isinta > 0) then
    do it=1,ias
      do l=1,leva
        do il=1,ilga
          if (2+abs(exponent(titm2(il,l,it)) - exponent(titm1(il,l,it))) &
              < maxexponent(titm2(il,l,it)) .and. titm1(il,l,it)/=0. ) then
            cfm=titm2(il,l,it)/titm1(il,l,it)
            timnt(il,l,:,it)=timnt(il,l,:,it)*cfm
          end if
        end do
      end do
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     * total aerosol mass for internally mixed aerosol species.
  !
  timt=timst
  do it=1,ias
    timt(:,:,:)=timt(:,:,:)+timnt(:,:,:,it)
  end do
  !
  !-----------------------------------------------------------------------
  !     * tracer tendencies.
  !
  do is=1,isinta
    pidn(:,:,iina(is))=(tint(:,:,is)-tin(:,:,is))
    pidm(:,:,iina(is))=(timt(:,:,is)-tim(:,:,is))
    where (2+abs(exponent(timst(:,:,is)) - exponent(timt(:,:,is))) &
        < maxexponent(timst(:,:,is)) .and. timt(:,:,is)/=0. )
      pidf(:,:,iina(is),kinta)= &
                                    (timst(:,:,is)/timt(:,:,is)-tifrcs(:,:,is))
    else where
      pidf(:,:,iina(is),kinta)=-tifrcs(:,:,is)
    end where
    do it=1,ias
      where (2+abs(exponent(timnt(:,:,is,it)) - exponent(timt(:,:,is))) &
          < maxexponent(timnt(:,:,is,it)) .and. timt(:,:,is)/=0. )
        pidf(:,:,iina(is),ita(it))= &
                                        (timnt(:,:,is,it)/timt(:,:,is)-tifrcn(:,:,is,it))
      else where
        pidf(:,:,iina(is),ita(it))=-tifrcn(:,:,is,it)
      end where
    end do
  end do
  !
  return
end subroutine extac
