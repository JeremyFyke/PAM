!> \file
!> \brief Calculates cloud condensation number nuclei concentration for
!>        given maximum supersaturation in cloud layer.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine ccnc(cecdnc,cerci,cicdnc,circi,cewetrb,ceddnsl, &
                      ceddnis,cenuio,cemolw,cekappa,ciwetrb,ciddnsl, &
                      ciddnis,cinuio,cimolw,cikappa,ciepsm,pen0, &
                      pephi0,pepsi,pephis0,pedphi0,pin0,piphi0, &
                      pipsi,piphis0,pidphi0,sv,ta, &
                      lb,lt,l0,ilgat,klclc,ilgatt,ilga,leva)
  !
  use sdparm, only : iexkap,iinkap,isaext,isaint,kext,kint, &
                         pedryr,peismnk,peismxk,pidryr,r0,yna,ysmall,ytiny
  use scparm, only : isextb,isintb
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(in) :: ilgatt !< Total number of cloud grid points
  real, intent(inout), dimension(ilga,leva,kext) :: cecdnc !< Cloud droplet number concentration from integration of number
  !< size distribution. For externally mixed aerosols.
  real, intent(inout), dimension(ilga,leva,kext) :: cerci !< Critical droplet radius for externally mixed aerosols
  real, intent(inout), dimension(ilga,leva)      :: cicdnc !< Cloud droplet number concentration from integration of number
  !< size distribution. For internally mixed aerosols.
  real, intent(inout), dimension(ilga,leva)      :: circi !< Critical droplet radius for internally mixed aerosols
  real, intent(inout), dimension(ilga,leva) :: sv !< Vertical profile of supersaturation
  real, intent(in), dimension(ilga,leva) :: ta !< Air temperature \f$[K]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pephis0 !< Dry particle size ln(Rp /R0) at the boundaries of
  !< the size sections for externally mixed aerosol
  real, intent(in), dimension(ilga,leva,isaext) :: pedphi0 !< Dry particle radius in the centres of the size
  !< sections for externally mixed aerosol \f$[m]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piphis0 !< Dry particle size ln(Rp /R0) at the boundaries of
  !< the size sections for internally mixed aerosol
  real, intent(in), dimension(ilga,leva,isaint) :: pidphi0 !< Dry particle radius in the centres of the size
  !< sections for internally mixed aerosol \f$[m]\f$
  real, intent(in), dimension(ilga,leva,isextb) :: cewetrb !< Radius for wet externally mixed aerosol particles
  real, intent(in), dimension(ilga,leva,isextb) :: ceddnsl !< Dry particle densities (externally mixed aerosols) for soluble aerosol
  real, intent(in), dimension(ilga,leva,isextb) :: ceddnis !< Density of insoluble material for externally mixed aerosol types
  real, intent(in), dimension(ilga,leva,isextb) :: cenuio !< Number of ions in solution for externally mixed aerosol
  real, intent(in), dimension(ilga,leva,isextb) :: cemolw !< Molecular weight of ions in solution for externally mixed aerosol types
  real, intent(in), dimension(ilga,leva,isextb) :: cekappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, intent(in), dimension(ilga,leva,isintb) :: ciwetrb !< Radius for wet internally mixed aerosol particles
  real, intent(in), dimension(ilga,leva,isintb) :: ciddnsl !< Dry particle densities (internally mixed aerosols) for soluble aerosol fractions
  real, intent(in), dimension(ilga,leva,isintb) :: ciddnis !< Dry particle densities (internally mixed aerosols) for insoluble aerosol fractions \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva,isintb) :: cinuio !< Number of ions in solution for internally mixed aerosol
  real, intent(in), dimension(ilga,leva,isintb) :: cimolw !< Molecular weight of ions in solution for internally mixed aerosol types
  real, intent(in), dimension(ilga,leva,isintb) :: cikappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, intent(in), dimension(ilga,leva,isintb) :: ciepsm !< Fraction of soluble mass for internally mixed aerosol types
  !
  integer, intent(in), dimension(ilgatt) :: ilgat !<
  integer, intent(in), dimension(ilgatt) :: lb !< bottom index for cloud layers
  integer, intent(in), dimension(ilgatt) :: lt !< top index for cloud layers
  integer, intent(in), dimension(ilgatt) :: l0 !<
  logical, intent(in), dimension(ilga,leva) :: klclc !<
  !
  !     * parameters.
  !
  integer, parameter :: levat=1 !<
  !
  !     internal work variables
  !
  real, dimension(ilgatt,levat,isaext) :: ten0 !<
  real, dimension(ilgatt,levat,isaext) :: tephi0 !<
  real, dimension(ilgatt,levat,isaext) :: tepsi !<
  real, dimension(ilgatt,levat,isaext) :: tephis0 !<
  real, dimension(ilgatt,levat,isaext) :: tedphi0 !<
  real, dimension(ilgatt,levat,kext)   :: terci !<
  real, dimension(ilgatt,levat,kext)   :: tecdnc !<
  real, dimension(ilgatt,levat,isaint) :: tin0 !<
  real, dimension(ilgatt,levat,isaint) :: tiphi0 !<
  real, dimension(ilgatt,levat,isaint) :: tipsi !<
  real, dimension(ilgatt,levat,isaint) :: tiphis0 !<
  real, dimension(ilgatt,levat,isaint) :: tidphi0 !<
  real, dimension(ilgatt,levat)        :: tirci !<
  real, dimension(ilgatt,levat)        :: ticdnc !<
  real, dimension(ilgatt,levat,isextb) :: tewetrb !<
  real, dimension(ilgatt,levat,isextb) :: teddnsl !<
  real, dimension(ilgatt,levat,isextb) :: teddnis !<
  real, dimension(ilgatt,levat,isextb) :: tenuio !<
  real, dimension(ilgatt,levat,isextb) :: temolw !<
  real, dimension(ilgatt,levat,isextb) :: tekappa !<
  real, dimension(ilgatt,levat,isextb) :: terc !<
  real, dimension(ilgatt,levat,isextb) :: tesc !<
  real, dimension(ilgatt,levat,isintb) :: tiwetrb !<
  real, dimension(ilgatt,levat,isintb) :: tiddnsl !<
  real, dimension(ilgatt,levat,isintb) :: tiddnis !<
  real, dimension(ilgatt,levat,isintb) :: tinuio !<
  real, dimension(ilgatt,levat,isintb) :: timolw !<
  real, dimension(ilgatt,levat,isintb) :: tikappa !<
  real, dimension(ilgatt,levat,isintb) :: tirc !<
  real, dimension(ilgatt,levat,isintb) :: tisc !<
  real, dimension(ilgatt,levat,isintb) :: tiepsm !<
  real, dimension(ilgatt,levat)        :: svt !<
  real, dimension(ilgatt,levat)        :: tat !<
  integer :: il !<
  integer :: ilo !<
  integer :: kl0 !<
  integer :: kx !<
  integer :: l !<
  integer :: ismin !<
  integer :: ismax !<
  real :: rmin !<
  real :: rmax !<
  !
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  if (kext > 0) then
    cecdnc=yna
    do kx=1,kext
      cerci(:,:,kx)=yna
    end do
  end if
  if (kint > 0) then
    cicdnc=yna
    circi=yna
  end if
  !
  !-----------------------------------------------------------------------
  !     * initialization of air and aerosol properties for subcloud layer.
  !
  do il=1,ilgatt
    ilo=ilgat(il)
    kl0=l0(il)
    svt(il,1)=sv(ilo,lb(il))
    tat(il,1)=ta(ilo,lb(il))
    if (isextb > 0) then
      teddnsl (il,1,:)=ceddnsl(ilo,kl0,:)
      teddnis (il,1,:)=ceddnis(ilo,kl0,:)
      tenuio  (il,1,:)=cenuio (ilo,kl0,:)
      tekappa (il,1,:)=cekappa(ilo,kl0,:)
      temolw  (il,1,:)=cemolw (ilo,kl0,:)
      tewetrb (il,1,:)=cewetrb(ilo,kl0,:)
    end if
    if (isaext > 0) then
      ten0   (il,1,:)=pen0   (ilo,kl0,:)
      tephi0 (il,1,:)=pephi0 (ilo,kl0,:)
      tepsi  (il,1,:)=pepsi  (ilo,kl0,:)
      tephis0(il,1,:)=pephis0(ilo,kl0,:)
      tedphi0(il,1,:)=pedphi0(ilo,kl0,:)
    end if
    if (isintb > 0) then
      tiddnsl (il,1,:)=ciddnsl(ilo,kl0,:)
      tiddnis (il,1,:)=ciddnis(ilo,kl0,:)
      tinuio  (il,1,:)=cinuio (ilo,kl0,:)
      tikappa (il,1,:)=cikappa(ilo,kl0,:)
      timolw  (il,1,:)=cimolw (ilo,kl0,:)
      tiwetrb (il,1,:)=ciwetrb(ilo,kl0,:)
      tiepsm  (il,1,:)=ciepsm (ilo,kl0,:)
    end if
    if (isaint > 0) then
      tin0   (il,1,:)=pin0   (ilo,kl0,:)
      tiphi0 (il,1,:)=piphi0 (ilo,kl0,:)
      tipsi  (il,1,:)=pipsi  (ilo,kl0,:)
      tiphis0(il,1,:)=piphis0(ilo,kl0,:)
      tidphi0(il,1,:)=pidphi0(ilo,kl0,:)
    end if
  end do
  !
  !     * diagnose ccn mass mixing ratio and critical radius.
  !
  call ccnpar(terc,tesc,tirc,tisc,tat,teddnsl,teddnis, &
                  tenuio,tekappa,temolw,tiddnsl,tiddnis,tinuio, &
                  tikappa,timolw,tiepsm,svt,ilgatt,levat, &
                  iexkap,iinkap)
  call cncdnca(tecdnc,terci,ticdnc,tirci,tewetrb,terc,tesc, &
                   tiwetrb,tirc,tisc,ten0,tephi0,tepsi,tephis0, &
                   tedphi0,tin0,tiphi0,tipsi,tiphis0,tidphi0,svt, &
                   ilgatt,levat)
  !
  !     * apply results to entire cloud layer.
  !
  do kx=1,kext
    do il=1,ilgatt
      ilo=ilgat(il)
      cecdnc(ilo,lt(il):lb(il),kx)=tecdnc(il,1,kx)
      cerci (ilo,lt(il):lb(il),kx)=terci (il,1,kx)
    end do
  end do
  if (kint > 0) then
    do il=1,ilgatt
      ilo=ilgat(il)
      cicdnc(ilo,lt(il):lb(il))=ticdnc(il,1)
      circi (ilo,lt(il):lb(il))=tirci (il,1)
    end do
  end if
!  do il=1,ilgatt
!    ilo=ilgat(il)
!    sv(ilo,lt(il):lb(il))=svt(il,1)
!  end do
  !
  !-----------------------------------------------------------------------
  !     * limit range for critical radius results.
  !
  do kx=1,kext
    ismin=peismnk(kx)
    ismax=peismxk(kx)
    rmin=pedryr(ismin)%vl
    rmax=pedryr(ismax)%vr
    where (abs(cerci(:,:,kx)-yna) > ytiny)
      cerci(:,:,kx)=min(max(cerci(:,:,kx),rmin),rmax)
    end where
  end do
  if (kint > 0) then
    rmin=pidryr(1)%vl
    rmax=pidryr(isaint)%vr
    where (abs(circi-yna) > ytiny)
      circi=min(max(circi,rmin),rmax)
    end where
  end if
  !
  return
end subroutine ccnc
