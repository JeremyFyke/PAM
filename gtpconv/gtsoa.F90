!> \file
!> \brief Gas-to-particle converstion for secondary organic aerosol.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine gtsoa (dgdt,pedndt,pedmdt,pidndt,pidmdt,pidfdt, &
                        peddn,pemas,pen0,penum,pephi0,pepsi,pewetrc, &
                        pifrc,piddn,pimas,pin0,pinum,piphi0,pipsi, &
                        piwetrc,t,rhoa,soapi,sgpr,dt,ilga,leva, &
                        dersn,dersm,dirsn,dirsmn,dirsms,decnd, &
                        dicnd,ierr)
  !
  use sdparm, only : aextf,aintf,iexoc,iinoc,iocs, &
                         isaext,isaint, &
                         isextoc,isintoc,itoc,kextoc,kint,kintoc, &
                         pedphis,pephiss, &
                         pidphis,piphiss, &
                         r0,ylarge,ysec,ysmall,ytiny
  use fpdef,  only : r8
  !
  implicit none
  !
  integer, intent(out) :: ierr !< Warning code index
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in) :: dt !<
  real, intent(out), dimension(ilga,leva) :: dgdt !< Gas-phase sulphuric acid (H2SO4) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva,isaext) :: pedndt !< Number tendency \f$[1/kg/sec]\f$, ext. mixture
  real, intent(out), dimension(ilga,leva,isaext) :: pedmdt !< mass tendency \f$[kg/kg/sec]\f$, ext. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !< Number tendency \f$[1/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !< Mass tendency \f$[kg/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !< Aerosol species mass fraction tendency
  !< \f$[1/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva) :: dersn !< Number residuum from numerical truncation in growth
  !< calculations \f$[kg/kg]\f$, ext. mixture
  real, intent(out), dimension(ilga,leva) :: dersm !< Mass residuum from numerical truncation in growth
  !< calculations \f$[kg/kg]\f$ ext. mixture
  real, intent(out), dimension(ilga,leva) :: decnd !< (NH4)2SO4 condensation rate \f$[kg/kg/sec]\f$ ext. mixture
  real, intent(out), dimension(ilga,leva) :: dirsmn !< Mass residuum for non-(NH4)2SO4 aerosol species from num.
  !< truncation in growth calculations \f$[kg/kg]\f$ int. mixture
  real, intent(out), dimension(ilga,leva) :: dirsn !< Number residuum from numerical truncation in growth
  !< calculations \f$[kg/kg]\f$ int. mixture
  real, intent(out), dimension(ilga,leva) :: dirsms !< Mass residuum for (NH4)2SO4 aerosol from num. truncationin
  !< growth calculations \f$[kg/kg]\f$ int. mixture
  real, intent(out), dimension(ilga,leva) :: dicnd !< (NH4)2SO4 condensation rate \f$[kg/kg/sec]\f$ int. mixture
  real, intent(in), dimension(ilga,leva) :: sgpr !< Gas-phase production rate of H2SO4 \f$[kg/kg/sec]\f$
  real, intent(in), dimension(ilga,leva) :: t !< Air temperature \f$ [K]\f$
  real, intent(in), dimension(ilga,leva) :: rhoa !< Air density \f$[kg/m3]\f$
  real, intent(in), dimension(ilga,leva) :: soapi !< Initial SOA precursor mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !< (Dry) density for externally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pemas !< Aerosol (dry) mass concentration for externally mixed
  !< aerosol \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
  !< amplitude) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: penum !< Aerosol number concentration for externally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
  !< width), ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
  !< mode size) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pewetrc !< Total/wet paricle radius \f$[m]\f$, ext. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piddn !< (Dry) density for internally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pimas !< Aerosol (dry) mass concentration for internally mixed
  !< aerosol \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
  !< amplitude) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pinum !< Aerosol number concentration for internally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
  !< width), int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
  !< mode size) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piwetrc !< Total/wet paricle radius \f$[m\f$, int. mixture
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  !
  !     internal work variables
  !
  real, dimension(ilga,leva,isintoc,iocs) :: timn !<
  real, dimension(ilga,leva,isintoc,iocs) :: tifrcn !<
  real(r8), dimension(ilga,leva,isextoc) :: tecndgp !<
  real(r8), dimension(ilga,leva,isextoc) :: tect1 !<
  real(r8), dimension(ilga,leva,isextoc) :: tect2 !<
  real, dimension(ilga,leva,isextoc) :: tewetrc !<
  real, dimension(ilga,leva,isextoc) :: teddn !<
  real, dimension(ilga,leva,isextoc) :: tecgr1 !<
  real, dimension(ilga,leva,isextoc) :: tecgr2 !<
  real, dimension(ilga,leva,isextoc) :: ten0 !<
  real, dimension(ilga,leva,isextoc) :: tephi0 !<
  real, dimension(ilga,leva,isextoc) :: tepsi !<
  real, dimension(ilga,leva,isextoc) :: tedphit !<
  real, dimension(ilga,leva,isextoc) :: tephist !<
  real, dimension(ilga,leva,isextoc) :: tecorf !<
  real, dimension(ilga,leva,isextoc) :: tedccnd !<
  real, dimension(ilga,leva,isextoc) :: tent !<
  real, dimension(ilga,leva,isextoc) :: tefrc !<
  real, dimension(ilga,leva,isextoc+1) :: tedryrt !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp0l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp1l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp2l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp3l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp4l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp5l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp6l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm1l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm2l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm3l !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp0r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp1r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp2r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp3r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp4r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp5r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp6r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm1r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm2r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm3r !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp0s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp1s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp2s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp3s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp4s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp5s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedp6s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm1s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm2s !<
  real(r8), dimension(ilga,leva,isextoc) :: tedm3s !<
  real(r8), dimension(ilga,leva,isintoc) :: ticndgp !<
  real(r8), dimension(ilga,leva,isintoc) :: tict1 !<
  real(r8), dimension(ilga,leva,isintoc) :: tict2 !<
  real, dimension(ilga,leva,isintoc) :: tiwetrc !<
  real, dimension(ilga,leva,isintoc) :: tiddn !<
  real, dimension(ilga,leva,isintoc) :: ticgr1 !<
  real, dimension(ilga,leva,isintoc) :: ticgr2 !<
  real, dimension(ilga,leva,isintoc) :: tin0 !<
  real, dimension(ilga,leva,isintoc) :: tiphi0 !<
  real, dimension(ilga,leva,isintoc) :: tipsi !<
  real, dimension(ilga,leva,isintoc) :: tidphit !<
  real, dimension(ilga,leva,isintoc) :: tiphist !<
  real, dimension(ilga,leva,isintoc) :: ticorf !<
  real, dimension(ilga,leva,isintoc) :: tidccnd !<
  real, dimension(ilga,leva,isintoc) :: tint !<
  real, dimension(ilga,leva,isintoc) :: tifrcs !<
  real, dimension(ilga,leva,isintoc+1) :: tidryrt !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp0l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp1l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp2l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp3l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp4l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp5l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp6l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm1l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm2l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm3l !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp0r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp1r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp2r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp3r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp4r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp5r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp6r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm1r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm2r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm3r !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp0s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp1s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp2s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp3s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp4s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp5s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidp6s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm1s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm2s !<
  real(r8), dimension(ilga,leva,isintoc) :: tidm3s !<
  real(r8), dimension(ilga,leva,isextoc) :: temt !<
  real(r8), dimension(ilga,leva,isintoc) :: timst !<
  real(r8), dimension(ilga,leva,isintoc,iocs) :: timnt !<
  real, dimension(ilga,leva,isextoc) :: ten !<
  real, dimension(ilga,leva,isextoc) :: tem !<
  real, dimension(ilga,leva,isintoc) :: tin !<
  real, dimension(ilga,leva,isintoc) :: tim !<
  real, dimension(ilga,leva,isintoc) :: timt !<
  real, dimension(ilga,leva,isintoc) :: tims !<
  real, dimension(ilga,leva,iocs) :: tirsmn !<
  real, dimension(ilga,leva,iocs) :: titm1 !<
  real, dimension(ilga,leva,iocs) :: titm2 !<
  real(r8), dimension(ilga,leva) :: dfsoap !<
  real(r8), dimension(ilga,leva) :: dbl1 !<
  real(r8), dimension(ilga,leva) :: dbl2 !<
  real(r8), dimension(ilga,leva) :: acnd !<
  real, dimension(ilga,leva) :: plfn !<
  real, dimension(ilga,leva) :: cndm !<
  real, dimension(ilga,leva) :: cndmx !<
  real, dimension(ilga,leva) :: termx !<
  real, dimension(ilga,leva) :: term1 !<
  real, dimension(ilga,leva) :: term2 !<
  real, dimension(ilga,leva) :: term3 !<
  real, dimension(ilga,leva) :: term4 !<
  real, dimension(ilga,leva) :: frp !<
  real, dimension(ilga,leva) :: plam !<
  real, dimension(ilga,leva) :: pertc !<
  real, dimension(ilga,leva) :: corfa !<
  real, dimension(ilga,leva) :: corfar !<
  real, dimension(ilga,leva) :: dtc !<
  real, dimension(ilga,leva) :: expt !<
  real, dimension(ilga,leva) :: sadt !<
  real, dimension(ilga,leva) :: ctmp !<
  real, dimension(ilga,leva) :: tecorfa !<
  real, dimension(ilga,leva) :: ticorfa !<
  real, dimension(isextoc) :: tecorfs !<
  real, dimension(isextoc+1) :: tedryr !<
  real, dimension(isextoc) :: tedryrc !<
  real, dimension(isintoc) :: ticorfs !<
  real, dimension(isintoc+1) :: tidryr !<
  real, dimension(isintoc) :: tidryrc !<
  integer, dimension(ilga,leva,isextoc) :: tei0l !<
  integer, dimension(ilga,leva,isextoc) :: tei0r !<
  integer, dimension(ilga,leva,isintoc) :: tii0l !<
  integer, dimension(ilga,leva,isintoc) :: tii0r !<
  real :: cfm !<
  real :: cfn !<
  real :: corfm !<
  real :: tecorfm !<
  real :: ticorfm !<
  real :: term5 !<
  real :: wrat !<
  integer :: inds !<
  integer :: il !<
  integer :: is !<
  integer :: it !<
  integer :: l !<
  !
  !     * numerical constants.
  !
  real, parameter :: yeps=0.1 ! threshold for convergence test
  integer, parameter :: iter=3 ! number of iterations for
  ! newton-rhapson calculation
  integer, parameter :: imodc=1 !<
  !
  !-----------------------------------------------------------------------
  !
  ierr=0
  !
  !     initialization.
  !
  if (isaext > 0) then
    pedndt=0.
    pedmdt=0.
  end if
  if (isaint > 0) then
    pidndt=0.
    pidmdt=0.
    pidfdt=0.
  end if
  !
  !     temporary aerosol fields for oc aerosol for dry
  !     and wet particle sizes for externally mixed aerosol type.
  !
  if (kextoc > 0) then
    do is=1,isextoc
      tewetrc(:,:,is)=pewetrc(:,:,iexoc(is))
      ten    (:,:,is)=penum  (:,:,iexoc(is))
      tem    (:,:,is)=pemas  (:,:,iexoc(is))
      teddn  (:,:,is)=peddn  (:,:,iexoc(is))
      ten0   (:,:,is)=pen0   (:,:,iexoc(is))
      tephi0 (:,:,is)=pephi0 (:,:,iexoc(is))
      tepsi  (:,:,is)=pepsi  (:,:,iexoc(is))
      tedphit(:,:,is)=pedphis(iexoc(is))
      tephist(:,:,is)=pephiss(iexoc(is))
      tedryrc(is)=aextf%tp(kextoc)%dryrc(is)
      tedryr(is)=aextf%tp(kextoc)%dryr(is)%vl
      tedryrt(:,:,is)=tedryr(is)
    end do
    tedryr(isextoc+1)=aextf%tp(kextoc)%dryr(isextoc)%vr
    tedryrt(:,:,isextoc+1)=tedryr(isextoc+1)
  end if
  !
  !     temporary aerosol fields for oc aerosol for dry
  !     and wet particle sizes for internally mixed aerosol type.
  !
  if (kintoc > 0) then
    do is=1,isintoc
      tiwetrc(:,:,is)=piwetrc(:,:,iinoc(is))
      tin    (:,:,is)=pinum  (:,:,iinoc(is))
      tim    (:,:,is)=pimas  (:,:,iinoc(is))
      tims   (:,:,is)=pimas  (:,:,iinoc(is)) &
                         *pifrc  (:,:,iinoc(is),kintoc)
      tifrcs (:,:,is)=pifrc  (:,:,iinoc(is),kintoc)
      do it=1,iocs
        timn(:,:,is,it)=pimas  (:,:,iinoc(is)) &
                           *pifrc  (:,:,iinoc(is),itoc(it))
        tifrcn(:,:,is,it)=pifrc(:,:,iinoc(is),itoc(it))
      end do
      tiddn  (:,:,is)=piddn  (:,:,iinoc(is))
      tin0   (:,:,is)=pin0   (:,:,iinoc(is))
      tiphi0 (:,:,is)=piphi0 (:,:,iinoc(is))
      tipsi  (:,:,is)=pipsi  (:,:,iinoc(is))
      tidphit(:,:,is)=pidphis(iinoc(is))
      tiphist(:,:,is)=piphiss(iinoc(is))
      tidryrc(is)=aintf%dryrc(iinoc(is))
      tidryr(is)=aintf%dryr(iinoc(is))%vl
      tidryrt(:,:,is)=tidryr(is)
    end do
    tidryr(isintoc+1)=aintf%dryr(aintf%tp(kintoc)%isce)%vr
    tidryrt(:,:,isintoc+1)=tidryr(isintoc+1)
  end if
  !
  !-----------------------------------------------------------------------
  !     diffusivity of soa precursors, mean free path, and rate
  !     coefficients for condensation of soa precursors onto pre-
  !     existing aerosol (cndgp, in 1/s).
  !
  term1=sqrt(t)
  term1=term1*t
  dfsoap = 2.150e-09_r8 * term1
  dbl1=1.62864e-25/t
  dbl2=sqrt(dbl1)
  frp = 3.372999311e+11_r8*dfsoap*dbl2
  wrat=1.
  acnd=0.
  if (isextoc > 0) then
    call grwtrm(tecndgp,tecgr1,tecgr2,tect1,tect2,ten0,ten,tewetrc, &
                    tedryrc,tedryr,teddn,tephi0,tepsi,tephist,tedphit, &
                    frp,dfsoap,wrat,rhoa,leva,ilga,isextoc)
    acnd=acnd+sum(tecndgp,dim=3)
  end if
  if (isintoc > 0) then
    call grwtrm(ticndgp,ticgr1,ticgr2,tict1,tict2,tin0,tin,tiwetrc, &
                    tidryrc,tidryr,tiddn,tiphi0,tipsi,tiphist,tidphit, &
                    frp,dfsoap,wrat,rhoa,leva,ilga,isintoc)
    acnd=acnd+sum(ticndgp,dim=3)
  end if
  !
  !-----------------------------------------------------------------------
  !     parameters for time-evolution of soa precursor concentrations
  !     to equilibrium solution (ctmp).
  !
  ctmp=sgpr/max(acnd,ytiny)
  plam=acnd
  dbl1=-plam*dt
  dbl2=exp(dbl1)
  expt=dbl2
  !
  !     time-integrated soa precursor concentration (sadt).
  !
  pertc=soapi-ctmp
  term2=pertc*(expt-1.)
  where (2+abs(exponent(term2) - exponent(plam)) &
      < maxexponent(term2) .and. plam/=0. )
    plfn=term2/plam
    sadt=ctmp*dt-plfn
  else where
    plfn=-pertc*dt
    sadt=soapi*dt+.5*sgpr*dt**2
  end where
  sadt=max(sadt,0.)
  !
  !     growth factor from time-integration of r*dr/dt. units: \f$m^2\f$.
  !     ysec is the threshold for the adjustment to time step.
  !
  tecorfm=1./ysec
  tecorfa=1./ysec
  if (isextoc > 0) then
    do is=1,isextoc
      tecgr1(:,:,is)=tecgr1(:,:,is)*sadt(:,:)
      tecgr2(:,:,is)=tecgr2(:,:,is)*sadt(:,:)
      term1=max(tecgr1(:,:,is)+tecgr2(:,:,is)*tedryr(is),ysmall)
      term2=max(tecgr1(:,:,is)+tecgr2(:,:,is)*tedryr(is+1),ysmall)
      tecorf(:,:,is)=ysec*min(tedryr(is)**2/term1(:,:), &
                                  tedryr(is+1)**2/term2(:,:))
    end do
    tecorf=min(1./ysec,tecorf)
    tecorfm=minval(tecorf)
    do l=1,leva
      do il=1,ilga
        tecorfs(:)=tecorf(il,l,:)
        tecorfa(il,l)=minval(tecorfs)
      end do
    end do
  end if
  ticorfm=1./ysec
  ticorfa=1./ysec
  if (isintoc > 0) then
    do is=1,isintoc
      ticgr1(:,:,is)=ticgr1(:,:,is)*sadt(:,:)
      ticgr2(:,:,is)=ticgr2(:,:,is)*sadt(:,:)
      term1=max(ticgr1(:,:,is)+ticgr2(:,:,is)*tidryr(is),ysmall)
      term2=max(ticgr1(:,:,is)+ticgr2(:,:,is)*tidryr(is+1),ysmall)
      ticorf(:,:,is)=ysec*min(tidryr(is)**2/term1(:,:), &
                                  tidryr(is+1)**2/term2(:,:))
    end do
    ticorf=min(1./ysec,ticorf)
    ticorfm=minval(ticorf)
    do l=1,leva
      do il=1,ilga
        ticorfs(:)=ticorf(il,l,:)
        ticorfa(il,l)=minval(ticorfs)
      end do
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     if necessary, adjust time step to limit aerosol growth
  !     if growth rate exceeds critical thrshold for treatment
  !     of condensation in subroutine pgrwth.
  !
  dtc=dt
  corfm=min(tecorfm,ticorfm)
  corfar=1.
  if (corfm < 1. ) then
    corfa=min(tecorfa,ticorfa)
    corfar=min(corfa,1.)
    sadt=sadt*corfar
    do is=1,isextoc
      tecgr1(:,:,is)=tecgr1(:,:,is)*corfar(:,:)
      tecgr2(:,:,is)=tecgr2(:,:,is)*corfar(:,:)
    end do
    do is=1,isintoc
      ticgr1(:,:,is)=ticgr1(:,:,is)*corfar(:,:)
      ticgr2(:,:,is)=ticgr2(:,:,is)*corfar(:,:)
    end do
    !
    !       iterate to obtain reduced time step.
    !
    termx=ctmp+pertc*expt
    where (termx < ytiny .and. corfa < 1. ) dtc=0.
    term2=0.
    do inds = 1,iter
      term1=pertc*(expt-1.)
      where (corfa < 1. .and. 2+abs(exponent(term1) - exponent(plam)) &
          < maxexponent(term1) .and. plam/=0. &
          .and. 2+abs(exponent(term2) - exponent(termx)) &
          < maxexponent(term2) .and. termx/=0. )
        plfn=term1/plam
        term2=ctmp*dtc-plfn-sadt
        dtc=min(max(dtc-term2/termx,0.),dt)
      end where
      expt=exp(-plam*dtc)
      termx=ctmp+pertc*expt
    end do
    term1=abs(term2)
    where (2+abs(exponent(term1) - exponent(sadt)) &
        < maxexponent(term1) .and. sadt/=0. )
      termx=term1/sadt
    else where
      termx=0.
    end where
    if (maxval(termx) > yeps) ierr=-2
    term1=pertc*(expt-1.)
    where (2+abs(exponent(term1) - exponent(plam)) &
        < maxexponent(term1) .and. plam/=0. )
      plfn=term1/plam
    else where
      plfn=-pertc*dtc
    end where
  end if
  if (minval(dtc) < dt) ierr=-3
  !
  !-----------------------------------------------------------------------
  !     change in soa precursor concentration from condensation.
  !
  do is=1,isextoc
    tedccnd(:,:,is)=-tecndgp(:,:,is)*sadt(:,:)/rhoa(:,:)
  end do
  do is=1,isintoc
    tidccnd(:,:,is)=-ticndgp(:,:,is)*sadt(:,:)/rhoa(:,:)
  end do
  !
  !     diagnose condensation rates.
  !
  decnd=0.
  dicnd=0.
  cndm=0.
  if (isextoc > 0) then
    termx=sum(tedccnd,dim=3)
    cndm=cndm+termx
    decnd=decnd-termx/dt
  end if
  if (isintoc > 0) then
    termx=sum(tidccnd,dim=3)
    cndm=cndm+termx
    dicnd=dicnd-termx/dt
  end if
  !
  !     adjust condensation rates to make sure that truncation errors
  !     in calculations of condensation rates do not lead to any
  !     negative soa precursor concentrations.
  !
  cndmx=-soapi-sgpr*dt
  termx=1.
  where (cndm < cndmx .and. &
      2+abs(exponent(cndmx) - exponent(cndm)) < maxexponent(cndmx) &
      .and. cndm/=0. )
    termx=cndmx/cndm
    cndm=cndmx
    decnd=decnd*termx
    dicnd=dicnd*termx
  end where
  do is=1,isextoc
    tedccnd(:,:,is)=tedccnd(:,:,is)*termx(:,:)
  end do
  do is=1,isintoc
    tidccnd(:,:,is)=tidccnd(:,:,is)*termx(:,:)
  end do
  !
  !-----------------------------------------------------------------------
  !     particle growth due to condensation/evaporation. the following
  !     calculations provide the updated size distributions for
  !     particle number,oc aerosol mass, and mass of other aerosol
  !     species after the condensation step.
  !
  dersn=0.
  dersm=0.
  if (isextoc > 0) then
    call pgrpar (tedp0l,tedp1l,tedp2l,tedp3l,tedp4l,tedp5l,tedp6l, &
                     tedm1l,tedm2l,tedm3l,tedp0r,tedp1r,tedp2r,tedp3r, &
                     tedp4r,tedp5r,tedp6r,tedm1r,tedm2r,tedm3r,tedp0s, &
                     tedp1s,tedp2s,tedp3s,tedp4s,tedp5s,tedp6s,tedm1s, &
                     tedm2s,tedm3s,tei0l,tei0r,tecgr1,tecgr2,ten0, &
                     tedryrt,tephist,tedphit,tephi0,tepsi,ilga,leva, &
                     isextoc,ierr,imodc)
    call pgrwth0(tent,dersn,tei0l,tei0r,tedp0l,tedp0r,tedp0s, &
                     ten0,ilga,leva,isextoc)
    tefrc(:,:,:)=1.
    call pgrwths(temt,dersm,tefrc,tei0l,tei0r, &
                     tedp0l,tedp1l,tedp2l,tedp3l,tedm1l,tedm2l,tedm3l, &
                     tedp0r,tedp1r,tedp2r,tedp3r,tedm1r,tedm2r,tedm3r, &
                     tedp0s,tedp1s,tedp2s,tedp3s,tedm1s,tedm2s,tedm3s, &
                     tecgr1,tecgr2,ten0,teddn,ilga,leva,isextoc)
  end if
  dirsn=0.
  dirsms=0.
  dirsmn=0.
  if (isintoc > 0) then
    call pgrpar (tidp0l,tidp1l,tidp2l,tidp3l,tidp4l,tidp5l,tidp6l, &
                     tidm1l,tidm2l,tidm3l,tidp0r,tidp1r,tidp2r,tidp3r, &
                     tidp4r,tidp5r,tidp6r,tidm1r,tidm2r,tidm3r,tidp0s, &
                     tidp1s,tidp2s,tidp3s,tidp4s,tidp5s,tidp6s,tidm1s, &
                     tidm2s,tidm3s,tii0l,tii0r,ticgr1,ticgr2,tin0, &
                     tidryrt,tiphist,tidphit,tiphi0,tipsi,ilga,leva, &
                     isintoc,ierr,imodc)
    call pgrwth0(tint,dirsn,tii0l,tii0r,tidp0l,tidp0r,tidp0s, &
                     tin0,ilga,leva,isintoc)
    call pgrwths(timst,dirsms,tifrcs,tii0l,tii0r, &
                     tidp0l,tidp1l,tidp2l,tidp3l,tidm1l,tidm2l,tidm3l, &
                     tidp0r,tidp1r,tidp2r,tidp3r,tidm1r,tidm2r,tidm3r, &
                     tidp0s,tidp1s,tidp2s,tidp3s,tidm1s,tidm2s,tidm3s, &
                     ticgr1,ticgr2,tin0,tiddn,ilga,leva,isintoc)
    if (iocs > 0) then
      tirsmn=0.
      call pgrwthn(timnt,tirsmn,tifrcn,tii0l,tii0r,tidp3l,tidp3r, &
                       tidp3s,tin0,tiddn,ilga,leva,iocs,isintoc)
      dirsmn=sum(tirsmn,dim=3)
    end if
  end if
  !
  !-----------------------------------------------------------------------
  !     number and mass fixers. this corrects for any truncation
  !     errors that may have occurred previously. the approach is
  !     to scale the total number and mass concentrations so that the
  !     final total mass will be consistent with the corresponding
  !     physico-chemical production and loss rates.
  !
  term1=0.
  term2=0.
  term3=0.
  term4=0.
  if (isextoc > 0) then
    tent=max(tent,0.)
    temt=max(temt,0._r8)
    term1=term1+sum(temt,dim=3)+dersm
    term2=term2+sum(tent,dim=3)+dersn
    term3=term3+sum(tem ,dim=3)
    term4=term4+sum(ten ,dim=3)
  end if
  if (isintoc > 0) then
    tint=max(tint,0.)
    timst=max(timst,0._r8)
    term1=term1+sum(timst,dim=3)+dirsms
    term2=term2+sum(tint ,dim=3)+dirsn
    term3=term3+sum(tims ,dim=3)
    term4=term4+sum(tin  ,dim=3)
    if (iocs > 0) then
      titm1=sum(timnt,dim=3)+tirsmn
      titm2=sum(timn ,dim=3)
    end if
  end if
  !
  do l=1,leva
    do il=1,ilga
      !
      !       correct aerosol number concentration.
      !
      if (2+abs(exponent(term4(il,l)) - exponent(term2(il,l))) &
          < maxexponent(term4(il,l)) .and. term2(il,l)/=0. ) then
        cfn=term4(il,l)/term2(il,l)
        if (isextoc > 0) tent(il,l,:)=tent(il,l,:)*cfn
        if (isintoc > 0) tint(il,l,:)=tint(il,l,:)*cfn
      end if
      !
      !       correct soa concentration.
      !
      term5=term3(il,l)-cndm(il,l)
      if (2+abs(exponent(term5) - exponent(term1(il,l))) &
          < maxexponent(term5) .and. term1(il,l)/=0. ) then
        cfm=term5/term1(il,l)
        if (isextoc > 0) temt (il,l,:)=temt (il,l,:)*cfm
        if (isintoc > 0) timst(il,l,:)=timst(il,l,:)*cfm
      end if
    end do
  end do
  !
  !     correct non-soa mass concentration.
  !
  if (isintoc > 0) then
    do it=1,iocs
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
  !     total aerosol mass for internally mixed aerosol species.
  !
  if (kintoc > 0) then
    timt=timst
    do it=1,iocs
      timt(:,:,:)=timt(:,:,:)+timnt(:,:,:,it)
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     soa precursor tendency.
  !
  dgdt=(sgpr*dt+cndm)/dt
  !
  !-----------------------------------------------------------------------
  !     tracer tendencies.
  !
  if (kextoc > 0) then
    do is=1,isextoc
      pedndt(:,:,iexoc(is))=(tent(:,:,is)-ten(:,:,is))/dt
      pedmdt(:,:,iexoc(is))=(temt(:,:,is)-tem(:,:,is))/dt
    end do
  end if
  if (kintoc > 0) then
    do is=1,isintoc
      pidndt(:,:,iinoc(is))=(tint(:,:,is)-tin(:,:,is))/dt
      pidmdt(:,:,iinoc(is))=(timt(:,:,is)-tim(:,:,is))/dt
      where (timt(:,:,is) > ytiny)
        pidfdt(:,:,iinoc(is),kintoc)= &
                                          (timst(:,:,is)/timt(:,:,is)-tifrcs(:,:,is))/dt
      else where
        pidfdt(:,:,iinoc(is),kintoc)=0.
      end where
      do it=1,iocs
        where (timt(:,:,is) > ytiny)
          pidfdt(:,:,iinoc(is),itoc(it))= &
                                              (timnt(:,:,is,it)/timt(:,:,is)-tifrcn(:,:,is,it))/dt
        else where
          pidfdt(:,:,iinoc(is),itoc(it))=0.
        end where
      end do
    end do
  end if
  !
  !     reset tendencies in case no condensation occurs to account
  !     for numerical truncation errors.
  !
  if (isextoc > 0) then
    do l=1,leva
      do il=1,ilga
        if (cndm(il,l) > -ytiny) then
          pedndt(il,l,:)=0.
          pedmdt(il,l,:)=0.
        end if
      end do
    end do
  end if
  if (isintoc > 0) then
    do l=1,leva
      do il=1,ilga
        if (cndm(il,l) > -ytiny) then
          pidndt(il,l,:)=0.
          pidmdt(il,l,:)=0.
          pidfdt(il,l,:,:)=0.
        end if
      end do
    end do
  end if
  !
  return
end subroutine gtsoa
!
!> \file
!! \subsection ssec_details Details
!! It is critical that the dry particle densities (PEDDN,
!! PIDDN) and mass fractions for internally mixed aerosol (PIFRC)
!! are consistent with the aerosol mass (PEMAS, PIMAS) and number
!! (PENUM, PINUM) concentrations. Make sure these are calculated
!! before this subroutine.
!! \n\n
!! PRIMARY INPUT/OUTPUT VARIABLES (ARGUMENT LIST):
!! |In/Out | Name   | Details                                                  |
!! |:------|:-------|:---------------------------------------------------------|
!! | O     | DGDT   |  GAS-PHASE SULPHURIC ACID (H2SO4) TENDENCY (KG/KG/SEC)|
!! | O     | DECND  |  (NH4)2SO4 CONDENSATION RATE (KG/KG/SEC), EXT. MIXTURE|
!! | O     | DERSM  |  MASS RESIDUUM FROM NUMERICAL TRUNCATION IN GROWTH CALCULATIONS (KG/KG), EXT. MIXTURE|
!! | O     | DERSN  |  NUMBER RESIDUUM FROM NUMERICAL TRUNCATION IN GROWTH CALCULATIONS (KG/KG), EXT. MIXTURE|
!! | O     | DICND  |  (NH4)2SO4 CONDENSATION RATE (KG/KG/SEC), INT. MIXTURE|
!! | O     | DINNCL |  (NH4)2SO4 NUMBER NUCLEATION RATE (1/KG/SEC), INT. MIXTURE|
!! | O     | DIRSMN |  MASS RESIDUUM FOR NON-(NH4)2SO4 AEROSOL SPECIES FROM NUM. TRUNCATION IN GROWTH CALCULATIONS (KG/KG), INT. MIXTURE|
!! | O     | DIRSN  |  NUMBER RESIDUUM FROM NUMERICAL TRUNCATION IN GROWTH CALCULATIONS (KG/KG), INT. MIXTURE|
!! | I     | DT     |  TIME STEP (SEC)|
!! | I     | H2SO4I |  INITIAL H2SO4 MIXING RATIO (KG/KG)|
!! | O     | IERR   |  WARNING CODE INDEX|
!! | I     | ILGA   |  NUMBER OF GRID POINTS IN HORIZONTAL DIRECTION|
!! | I     | LEVA   |  NUMBER OF GRID POINTA IN VERTICAL DIRECTION|
!! | I     | PEDDN  |  DENSITY OF DRY AEROSOL PARTICLE (KG/M3), EXT. MIXTURE|
!! | O     | PEDMDT |  MASS TENDENCY (KG/KG/SEC), EXT. MIXTURE|
!! | O     | PEDNDT |  NUMBER TENDENCY (1/KG/SEC), EXT. MIXTURE|
!! | I     | PEMAS  |  AEROSOL MASS CONCENTRATION (KG/KG), EXT. MIXTURE|
!! | I     | PEN0   |  1ST PLA SIZE DISTRIBUTION PARAMETER (AMPLITUDE), EXT. MIXTURE|
!! | I     | PENUM  |  AEROSOL NUMBER CONCENTRATION (1/KG), EXT. MIXTURE|
!! | I     | PEPHI0 |  3RD PLA SIZE DISTRIBUTION PARAMETER (MODE SIZE), EXT. MIXTURE|
!! | I     | PEPSI  |  2ND PLA SIZE DISTRIBUTION PARAMETER (WIDTH), EXT. MIXTURE|
!! | I     | PEWETRC|  TOTAL/WET PARICLE RADIUS (M), EXT. MIXTURE|
!! | I     | PIDDN  |  DENSITY OF DRY AEROSOL PARTICLE (KG/M3), INT. MIXTURE|
!! | O     | PIDFDT |  AEROSOL SPECIES MASS FRACTION TENDENCY (1/SEC), INT. MIXTURE|
!! | O     | PIDMDT |  MASS TENDENCY (KG/KG/SEC), INT. MIXTURE|
!! | O     | PIDNDT |  NUMBER TENDENCY (1/KG/SEC), INT. MIXTURE|
!! | I     | PIFRC  |  AEROSOL SPECIES MASS FRACTION|
!! | I     | PIMAS  |  AEROSOL MASS CONCENTRATION (KG/KG), INT. MIXTURE|
!! | I     | PIN0   |  1ST PLA SIZE DISTRIBUTION PARAMETER (AMPLITUDE), INT. MIXTURE|
!! | I     | PINUM  |  AEROSOL NUMBER CONCENTRATION (1/KG), INT. MIXTURE|
!! | I     | PIPHI0 |  3RD PLA SIZE DISTRIBUTION PARAMETER (MODE SIZE), INT. MIXTURE|
!! | I     | PIPSI  |  2ND PLA SIZE DISTRIBUTION PARAMETER (WIDTH), INT. MIXTURE|
!! | I     | PIWETRC|  TOTAL/WET PARICLE RADIUS (M), INT. MIXTURE|
!! | I     | RHOA   |  AIR DENSITY (KG/M3)|
!! | I     | SGPR   |  GAS-PHASE PRODUCTION RATE OF H2SO4 (KG/KG/SEC)|
!! | I     | SOAPI  |  INITIAL SOA PRECURSOR MIXING RATIO (KG/KG)|
!! | I     | T      |  AIR TEMPERATURE (K)|
!! SECONDARY INPUT/OUTPUT VARIABLES (VIA MODULES AND COMMON BLOCKS):
!! |In/Out | Name                  | Details                                                  |
!! |:------|:----------------------|:---------------------------------------------------------|
!! | I     | AEXTF%TP(:)%DRYRC(:)  | DRY PARTICLE RADIUS IN SECTION CENTRE (M), EXT. MIXTURE|
!! | I     | AEXTF%TP(:)%DRYR(:)%VL| LOWER DRY PARTICLE RADIUS FOR EACH SECTION (M), EXT. MIXTURE|
!! | I     | AEXTF%TP(:)%DRYR(:)%VR| UPPER DRY PARTICLE RADIUS FOR EACH SECTION (M), EXT. MIXTURE|
!! | I     | AINTF%DRYRC(:)        | DRY PARTICLE RADIUS IN SECTION CENTRE (M), INT. MIXTURE|
!! | I     | AINTF%DRYR(:)%VL      | LOWER DRY PARTICLE RADIUS FOR EACH SECTION (M), INT. MIXTURE|
!! | I     | AINTF%DRYR(:)%VR      | UPPER DRY PARTICLE RADIUS FOR EACH SECTION (M), INT. MIXTURE|
!! | I     | IEXOC                 | AEROSOL TRACER INDEX FOR ORGANIC CARBON, EXT. MIXTURE|
!! | I     | IINOC                 | AEROSOL TRACER INDEX FOR ORGANIC CARBON, INT. MIXTURE|
!! | I     | ISAEXT                | NUMBER OF AEROSOL TRACERS, EXT. MIXTURE|
!! | I     | ISAINT                | NUMBER OF AEROSOL TRACERS, INT. MIXTURE|
!! | I     | ISEXTOC               | NUMBER OF SECTIONS FOR OC, EXT. MIXTURE|
!! | I     | ISINTOC               | NUMBER OF SECTIONS FOR OC, INT. MIXTURE|
!! | I     | IOCS                  | NUMBER OF NON-OC AEROSOL SPECIES, INT. MIXTURE|
!! | I     | KEXTOC                | SPECIES INDEX FOR OC, EXT. MIXTURE|
!! | I     | KINT                  | NUMBER OF INTERNALLY MIXED AEROSOL TYPES, INT. MIXTURE|
!! | I     | KINTOC                | SPECIES INDEX FOR OC, INT. MIXTURE|
!! | I     | PEDPHIS               | SECTION WIDTH, EXT. MIXTURE|
!! | I     | PEPHISS               | LOWER DRY PARTICLE SIZE (=LOG(R/R0)), EXT. MIXTURE|
!! | I     | PIDPHIS               | SECTION WIDTH, INT. MIXTURE|
!! | I     | PIPHISS               | LOWER DRY PARTICLE SIZE (=LOG(R/R0)), INT. MIXTURE|
!! | I     | YLARGE                | LARGE NUMBER|
!! | I     | YSEC                  | SECURITY PARAMETER FOR ADJUSTMENT OF TIMESTEP|
!! | I     | YSMALL                | SMALL NUMBER|
!! | I     | YTINY                 | SMALLEST VALID NUMBER|
