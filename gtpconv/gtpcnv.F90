!> \file
!> \brief Gas-to-particle conversion for ammonium-sulphate aerosol.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
!
subroutine gtpcnv (dh2so4dt,dhno3dt,dnh3dt,dsoapdt,pidndt,pidmdt,pidfdt, &
                   pifrc,pifrcs,piddn,pimas,pin0,pinum,piphi0,pipsi, &
                   piwetrc,pimol,g_h_hso4,g_h2_so4,g_h_no3,g_nh4_no3,t,p,rh, &
                   rhoa,h2so4i,soapi,hno3i,nh3i,cnh3v,sgpr,pblts,piph, &
                   dt,ilga,leva,dirsn,dirsm,dinncl,dicncl,dicnd,ierr)
  !
  use sdparm, only : aintf,isaint,kint,kints,kintso4,kintno3,kintnh4,kintoc, &
                     pidphis,piphiss,pigas,wamsul,wh2so4,wnh3,wnh4,whno3, &
                     wno3,wso4,wsoap,mh2so4,mnh3,mhno3,msoap,ngasgp,densslt,wslt, &
                     sltname,pislti,sintf,ylarge,ylarge8,yna,ypi,ysec,ysecs,ysmall,ytiny,ytiny8,ina
  use sdcode, only : sdintb
  use fpdef,  only : r8
  !
  implicit none
  !
   interface 
    subroutine tdeqsfc(chno3,cnh3,csoap, &
                       chno3inf,cnh3inf,dgce,g_h_hso4,g_h2_so4,g_h_no3,g_nh4_no3, &
                       t,rho,pimol,piph,dt,ilga,leva)
      use sdparm, only : isaint, ngasgp, kints   
      use fpdef,  only : r8
      integer, intent(in) :: ilga
      integer, intent(in) :: leva
      real, intent(in) :: dt
      real, intent(in), dimension(ilga,leva) :: cnh3inf, chno3inf
      real, intent(in), dimension(ilga,leva,isaint,kints) :: pimol
      real(r8), intent(in), dimension(ilga,leva,isaint,ngasgp) :: dgce
      real, intent(in), dimension(ilga,leva), target :: t
      real, intent(in), dimension(ilga,leva) :: rho
      real, intent(out), dimension(ilga,leva,isaint) :: chno3, cnh3, csoap, piph
      real, intent(inout), dimension(ilga,leva,isaint), target :: g_h_hso4
      real, intent(inout), dimension(ilga,leva,isaint), target :: g_h2_so4
      real, intent(inout), dimension(ilga,leva,isaint), target :: g_h_no3
      real, intent(inout), dimension(ilga,leva,isaint), target :: g_nh4_no3
    end subroutine tdeqsfc
   end interface
   
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in) :: dt !<
  real, intent(out), dimension(ilga,leva) :: dh2so4dt !< Gas-phase sulfuric acid (H2SO4) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva) :: dhno3dt !< Gas-phase nitric acid (HNO3) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva) :: dnh3dt !< Gas-phase ammonia (NH3) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva) :: dsoapdt !< Secondary organic aerosol precursor gas (SOAP) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !< Number tendency \f$[1/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !< Mass tendency \f$[kg/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !< Aerosol species mass fraction tendency
  !< \f$[1/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva) :: dinncl !< (NH4)2SO4 number nucleation rate \f$[1/kg/sec]\f$ int. mixture
  real, intent(out), dimension(ilga,leva) :: dicncl !< (NH4)2SO4 mass nucleation rate \f$[kg/kg/sec]\f$ int. mixture
  real, intent(out), dimension(ilga,leva) :: dirsn !< Number residuum from numerical truncation in growth
  !< calculations \f$[kg/kg]\f$ int. mixture
  real, intent(out), dimension(ilga,leva,kint) :: dirsm !< Mass residuum for (NH4)2SO4 aerosol from num. truncation in
  !< growth calculations \f$[kg/kg]\f$ int. mixture
  real, intent(out), dimension(ilga,leva,kint) :: dicnd !< Mass condensation rate \f$[kg/kg/sec]\f$ int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: piph !< Aerosol ph value, int. mixture
  integer, intent(in), dimension(ilga) :: pblts !< Offset index for vertical axis, indicating topmost point
  !< in boundary layer
  real, intent(in), dimension(ilga,leva) :: sgpr !< Gas-phase production rate of H2SO4 \f$[kg/kg/sec]\f$
  real, intent(in), dimension(ilga,leva) :: t !< Air temperature \f$ [K]\f$
  real, intent(in), dimension(ilga,leva) :: p !< Air pressure \f$[Pa]\f$
  real, intent(in), dimension(ilga,leva) :: rh !< Relative Humidity \f$[dimensionless]\f$
  real, intent(in), dimension(ilga,leva) :: rhoa !< Air density \f$[kg/m3]\f$
  real, intent(in), dimension(ilga,leva) :: h2so4i !< Initial H2SO4 mass mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva) :: hno3i !< Initial HNO3 mass mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva) :: nh3i !< Initial NH3 mass mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva) :: soapi !< Initial SOAP mass mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva) :: cnh3v !< Gas-phase ammonia (NH3) volume mixing ratio
  real, intent(inout), dimension(ilga,leva,isaint) :: g_h_hso4
  real, intent(inout), dimension(ilga,leva,isaint) :: g_h2_so4
  real, intent(inout), dimension(ilga,leva,isaint) :: g_h_no3
  real, intent(inout), dimension(ilga,leva,isaint) :: g_nh4_no3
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
  real, intent(in), dimension(ilga,leva,isaint,kints) :: pimol !< Species molality \f$[mol/kg^3]\f$, internal mixture
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  real, intent(in), dimension(ilga,leva,isaint,kints) :: pifrcs !< Aerosol (dry) mass fraction of salts for internally mixed aerosol
  integer, intent(out) :: ierr !< Warning code index
  !
  !     internal work variables
  !
  integer, parameter :: ida=40 !<
  integer, parameter :: idam=ida-1 !<
  real, dimension(ilga,leva,idam) :: acoef !<
  real, dimension(ilga,leva,idam) :: bcoef !<
  real, dimension(ida) :: ch2so4 !<
  real, dimension(ida) :: epsc !<
  real, dimension(ngasgp) :: wrat !<
  real, dimension(ilga,leva) :: chno3 !<
  real, dimension(ilga,leva) :: cnh3 !<
  real, dimension(ilga,leva) :: dchno3 !<
  real, dimension(ilga,leva) :: dcnh3 !<
  real, dimension(ilga,leva) :: dcsoap !<
  real(r8) :: ccoef !<
  real(r8) :: ccoefb !<
  real(r8) :: ctmpxa !<
  real(r8) :: ctmpxb !<
  real :: ym3tocm3 !<
  real :: ysdunne !<
  real, dimension(20) :: adu !<
  integer :: iter !<
  integer :: is !<
  integer :: isl !<
  integer :: ish !<
  integer :: isi !<
  integer :: inds !<
  integer :: il !<
  integer :: l !<
  integer :: i !<
  integer :: k !<
  integer :: kx !<
  integer :: islt !<
  real :: fmuls !<
  real :: fmulorg !<
  real :: pmassin !<
  real :: pmass !<
  real :: pdiam !<
  real :: ysclrf !<
  real :: atmn !<
  real :: atmx !<
  real :: pdiamin !<
  real :: cfn !<
  real :: cfm !<
  real :: term6 !<
  real :: sltmw !<
  real :: sltscl !<
  !
  !     declare numerical constants.
  !
  real, parameter :: ywg=1. ! weighting for initial h2so4
  real, parameter :: yeps=0.1 ! threshold for convergence test
  real, parameter :: yred=0. ! step size for nucleation calls
  real, parameter :: yscale=1.e+15 ! factor for conversion mol->fmol
  integer, parameter :: itern=5 ! number of iterations for h2so4 budget balance
  integer, parameter :: imodc=1 !<
  integer, parameter :: imeth=3 !<
  logical, parameter :: kblncl=.false. !< switch for turning on boundary nucleation
  logical, parameter :: krcycl=.true. !< switch fo re-inserting residual aerosol mass and number
                                      !< into the largest size section to ensure that the particles
                                      !< cannot outgrow the simulated size distribution range
  !
  !     * local fields.
  !
  real, dimension(ilga,leva,isaint,kint) :: tims
  real(r8), dimension(ilga,leva,isaint,kint) :: timst
  real(r8), dimension(ilga,leva,isaint,kint) :: dacnd
  real, dimension(ilga,leva,kint) :: pimtot 
  real, dimension(ilga,leva,isaint) :: tint
  real, dimension(ilga,leva,isaint) :: timt
  real, dimension(ilga,leva,isaint,ngasgp) :: ticgr1
  real, dimension(ilga,leva,isaint,ngasgp) :: ticgr2
  real, dimension(ilga,leva,isaint) :: ticgr1t
  real, dimension(ilga,leva,isaint) :: ticgr2t
  real(r8), dimension(ilga,leva,isaint,kint) :: ticar1
  real(r8), dimension(ilga,leva,isaint,kint) :: ticar2
  real(r8), dimension(ilga,leva,isaint,ngasgp) :: ticndgp 
  real, dimension(ilga,leva,isaint) :: tidphit
  real, dimension(ilga,leva,isaint) :: tiphist
  integer, dimension(ilga,leva,isaint) :: tii0l 
  integer, dimension(ilga,leva,isaint) :: tii0r
  real(r8), dimension(ilga,leva,isaint) :: tidp0l
  real(r8), dimension(ilga,leva,isaint) :: tidp1l
  real(r8), dimension(ilga,leva,isaint) :: tidp2l
  real(r8), dimension(ilga,leva,isaint) :: tidp3l
  real(r8), dimension(ilga,leva,isaint) :: tidp4l
  real(r8), dimension(ilga,leva,isaint) :: tidp5l
  real(r8), dimension(ilga,leva,isaint) :: tidp6l
  real(r8), dimension(ilga,leva,isaint) :: tidm1l
  real(r8), dimension(ilga,leva,isaint) :: tidm2l
  real(r8), dimension(ilga,leva,isaint) :: tidm3l
  real(r8), dimension(ilga,leva,isaint) :: tidp0r
  real(r8), dimension(ilga,leva,isaint) :: tidp1r
  real(r8), dimension(ilga,leva,isaint) :: tidp2r
  real(r8), dimension(ilga,leva,isaint) :: tidp3r
  real(r8), dimension(ilga,leva,isaint) :: tidp4r
  real(r8), dimension(ilga,leva,isaint) :: tidp5r
  real(r8), dimension(ilga,leva,isaint) :: tidp6r
  real(r8), dimension(ilga,leva,isaint) :: tidm1r
  real(r8), dimension(ilga,leva,isaint) :: tidm2r
  real(r8), dimension(ilga,leva,isaint) :: tidm3r
  real(r8), dimension(ilga,leva,isaint) :: tidp0s
  real(r8), dimension(ilga,leva,isaint) :: tidp1s
  real(r8), dimension(ilga,leva,isaint) :: tidp2s
  real(r8), dimension(ilga,leva,isaint) :: tidp3s
  real(r8), dimension(ilga,leva,isaint) :: tidp4s
  real(r8), dimension(ilga,leva,isaint) :: tidp5s
  real(r8), dimension(ilga,leva,isaint) :: tidp6s
  real(r8), dimension(ilga,leva,isaint) :: tidm1s
  real(r8), dimension(ilga,leva,isaint) :: tidm2s
  real(r8), dimension(ilga,leva,isaint) :: tidm3s
  real, dimension(ilga,leva,isaint+1) :: tidryrt 
  real, dimension(isaint+1) :: tidryr 
  real, dimension(isaint) :: tidryrc
  real, dimension(ilga,leva,isaint) :: chno3sfc
  real, dimension(ilga,leva,isaint) :: cnh3sfc
  real, dimension(ilga,leva,isaint) :: cno3
  real, dimension(ilga,leva,isaint) :: cnh4
  real, dimension(ilga,leva,isaint) :: cnh4s
  real, dimension(ilga,leva,isaint) :: csoapsfc
  real, dimension(ilga,leva) :: tixncl 
  real(r8), dimension(ilga,leva) :: gnucla
  real(r8), dimension(ilga,leva) :: gnuclb
  real(r8), dimension(ilga,leva) :: gnuclc
  real(r8), dimension(ilga,leva) :: gnucll
  real(r8), dimension(ilga,leva) :: gnuclh
  real(r8), dimension(ilga,leva) :: afuna
  real(r8), dimension(ilga,leva) :: afunb
  real(r8), dimension(ilga,leva) :: afunc
  real(r8), dimension(ilga,leva) :: anucl
  real, dimension(ilga,leva) :: bnucl
  real(r8), dimension(ilga,leva) :: sxp
  real(r8), dimension(ilga,leva) :: sxpt
  real(r8), dimension(ilga,leva) :: ctmp
  real(r8), dimension(ilga,leva,ngasgp) :: acnd
  real(r8), dimension(ilga,leva) :: acndso4
  real, dimension(ilga,leva) :: plfn
  real, dimension(ilga,leva,isaint) :: pcor
  real, dimension(ilga,leva,isaint) :: pcorx
  real, dimension(ilga,leva,kint) :: picndm 
  real, dimension(ilga,leva,isaint,kint) :: pigcnd
  real, dimension(ilga,leva,isaint,kint) :: pisclm
  real, dimension(ilga,leva) :: effc
  real(r8), dimension(ilga,leva) :: termx
  real(r8), dimension(ilga,leva) :: termy
  real(r8), dimension(ilga,leva) :: term1
  real(r8), dimension(ilga,leva) :: term2
  real(r8), dimension(ilga,leva,isaint) :: term1s
  real(r8), dimension(ilga,leva,isaint) :: term2s
  real(r8), dimension(ilga,leva) :: term3
  real(r8), dimension(ilga,leva) :: term4
  real(r8), dimension(ilga,leva) :: term5
  real(r8), dimension(ilga,leva,kint) :: totm
  real(r8), dimension(ilga,leva) :: totn
  real(r8), dimension(ilga,leva) :: sgprt
  real(r8), dimension(ilga,leva) :: h2so4t
  real(r8), dimension(ilga,leva) :: h2so4a
  real(r8), dimension(ilga,leva) :: h2so4b
  real(r8), dimension(ilga,leva) :: h2so4c
  real(r8), dimension(ilga,leva) :: h2so4l
  real(r8), dimension(ilga,leva) :: h2so4h
  real(r8), dimension(ilga,leva) :: h2so4eq
  real(r8), dimension(ilga,leva) :: soapt
  real(r8), dimension(ilga,leva,ngasgp) :: diffg
  real, dimension(ilga,leva,ngasgp) :: frp
  real, dimension(ilga,leva) :: plam
  real, dimension(ilga,leva) :: pertcx
  real, dimension(ilga,leva) :: pertcxmax
  real, dimension(ilga,leva,isaint) :: pertcnh3
  real, dimension(ilga,leva,isaint) :: pertchno3
  real, dimension(ilga,leva) :: pertcnh3t
  real, dimension(ilga,leva) :: pertchno3t
  real, dimension(ilga,leva) :: pertc
  real(r8), dimension(ilga,leva) :: expt
  real(r8), dimension(ilga,leva) :: exptnh4
  real(r8), dimension(ilga,leva) :: exptno3
  real(r8), dimension(ilga,leva) :: exptso4
  real(r8), dimension(ilga,leva) :: exptsoap
  real(r8), dimension(ilga,leva) :: sadtso4
  real(r8), dimension(ilga,leva,ngasgp) :: sadt
  real(r8), dimension(ilga,leva,ngasgp) :: dgcet
  real(r8), dimension(ilga,leva,isaint,ngasgp) :: dgce
  real(r8), dimension(ilga,leva,isaint,ngasgp) :: dgcnd
  real(r8), dimension(ilga,leva) :: ctmpx
  real(r8), dimension(ilga,leva) :: ctmpy
  real(r8), dimension(ilga,leva) :: ctmpmx
  real(r8), dimension(ilga,leva) :: fmulf
  real, dimension(ilga,leva,ida) :: ch2so4f
  real, dimension(ilga,leva,ida) :: epscf
  real(r8), dimension(ilga,leva) :: dbl1
  real(r8), dimension(ilga,leva) :: dbl2
  real(r8), dimension(ilga,leva) :: dbl3
  real(r8), dimension(ilga,leva) :: cnh3n
  real(r8), dimension(ilga,leva) :: cnh3ch
  real(r8), dimension(ilga,leva) :: rkbn 
  real(r8), dimension(ilga,leva) :: rkbch
  real(r8), dimension(ilga,leva) :: rktn
  real(r8), dimension(ilga,leva) :: rktch
  real(r8), dimension(ilga,leva) :: dualfa
  real(r8), dimension(ilga,leva) :: prion
  real(r8), dimension(ilga,leva) :: sclncl
  real :: amol
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  ierr=0
  if (imeth == 3) then
    iter=1
  else
    iter=5
  end if
  pidndt=0.
  pidmdt=0.
  pidfdt=0.
  !
  !     temporary aerosol fields for sulfate aerosol for dry
  !     and wet particle sizes for internally mixed aerosol type.
  !
  do is=1,isaint
    do k=1,kint
      tims(:,:,is,k)=pimas(:,:,is) * pifrc(:,:,is,k)
    end do
    tidphit(:,:,is)=pidphis(is)
    tiphist(:,:,is)=piphiss(is)
    tidryrc(is)=aintf%dryrc(is)
    tidryr(is)=aintf%dryr(is)%vl
    tidryrt(:,:,is)=tidryr(is)
  end do
  tidryr(isaint+1)=aintf%dryr(aintf%tp(kintso4)%isce)%vr
  tidryrt(:,:,isaint+1)=tidryr(isaint+1)
  !
  !    ammonium concentrations: total and in sulfur-compounds (fmol/m3)
  !
  if (kintnh4 > 0) then
    cnh4s=0.
    do is=1,isaint
      cnh4(:,:,is)=pimas(:,:,is)*pifrc(:,:,is,kintnh4)*rhoa*yscale/wnh4
      isi=sintf%isaer(is)%isi
      do kx=1,kints
        if      (sltname(pislti(kx))=='nh4_2_so4    ') then
          amol=2.
        else if (sltname(pislti(kx))=='nh4_3_h_so4_2') then
          amol=3.
        else if (sltname(pislti(kx))=='nh4_hso4     ') then
          amol=1.
        else
          amol=0.
        end if
        cnh4s(:,:,is)=cnh4s(:,:,is)+amol*pimas(:,:,is)*pifrcs(:,:,isi,kx)*rhoa*yscale/wslt(pislti(kx))
      end do
    end do
  end if 
  !
  !    nitrate concentration (fmol/m3)
  !
  if (kintno3 > 0) then
    do is=1,isaint
      cno3(:,:,is)=pimas(:,:,is)*pifrc(:,:,is,kintno3)*rhoa*yscale/wno3
    end do
  end if 
  !
  !-----------------------------------------------------------------------
  !     gas diffusivity, mean free path, and rate coefficients for
  !     condensation onto pre-existing aerosol (cndgp, in 1/s).
  !
  call gasdiff(diffg,frp,t,p,leva,ilga,ngasgp)
  !
  !     condensation rate scaling factors, given as ratio of the molecular
  !     weight of the aerosol species over the weight of the gas which
  !     leads to the formation of the aerosol species.
  !
  if ( kintso4 > 0 .and. kintnh4 > 0 ) then
    wrat(mh2so4)=wso4/wh2so4
    wrat(mnh3)=wnh4/wnh3
    wrat(mhno3)=wno3/whno3
    wrat(msoap)=1.
  else if ( kintso4 > 0 ) then
    wrat=1.
    wrat(mh2so4)=wamsul/wh2so4
  endif
  !
  !     condensation rates
  !
  acnd=0.
  call grwtrm(ticndgp,ticgr1,ticgr2,pin0,pinum,piwetrc, &
              tidryrc,tidryr,piddn,piphi0,pipsi,tiphist,tidphit, &
              frp,diffg,wrat,rhoa,leva,ilga,ngasgp,isaint)
  acnd=acnd+sum(ticndgp,dim=3)
  acndso4 = acnd(:,:,mh2so4)
  !
  !-----------------------------------------------------------------------
  !     scale initial sulfuric acid production rate and concentration
  !     in order to obtain units fmol/m3/sec resp. fmol/m3.
  !
  fmuls=wh2so4/yscale
  sgprt=sgpr*rhoa/fmuls
  h2so4t = max(h2so4i*rhoa/fmuls,0.)
  fmulorg=wsoap/yscale
  soapt = max(soapi*rhoa/fmulorg,0.)
  !
  !-----------------------------------------------------------------------
  !     mass and diameter of nucleation particles. if ammonium is not explicitly 
  !     simulated then chemical composition of the nucleation particles is
  !     that of ammonium sulfate. Otherwise, sulfate is generated, with
  !     subsequent neutralization assuming a thermodyanmic equilibrium.
  !
  pmassin=0.
  pdiamin=0.
  if ( kintso4 > 0 .and. kintnh4 > 0 ) then
    islt=4
    sltscl=0.
  else if (kintso4 > 0) then
    islt=1
    sltscl=2.*wnh3/wh2so4
  else
    call xit('GTPCNV',-1)
  end if
  sltmw=wslt(islt)
  pmassin=(4.*ypi/3.)*densslt(islt)*tidryr(1)**3
  pdiamin=tidryr(1)**3
  pmass=pmassin
  pdiam=2.*1.e+09*(pdiamin)**(1./3.)
  if (imeth==1) then
    !
    !       Kulmala's parameterization of nulceation.
    !
    call bhnucl(sxp,anucl,t,rh,pmass,yscale,ilga,leva)
  else if (imeth==2) then
    !
    !       Tabulated results for merikanto's parameterization of nulceation.
    !
    call tbnucl(acoef,bcoef,ch2so4,epsc,t,cnh3v,pmass, &
                ilga,leva,ida,idam)
    ysclrf=1.e+09
    acoef=acoef*yscale/ysclrf
    ch2so4=ch2so4*yscale/ysclrf
    epsc=epsc*yscale/ysclrf
  else if (imeth==3) then
    !
    !      Dunne's parameterization of nucleation at high h2so4 conc.
    !
    h2so4a=max(h2so4t,ytiny)
    call dunnepar(sclncl,adu,cnh3n,cnh3ch,rkbn,rkbch,rktn,rktch, &
                  dualfa,prion,t,rh,rhoa,h2so4a,cnh3v,yscale, &
                  ym3tocm3,ysdunne,ilga,leva)
    call dunucl(gnucla,h2so4a,sxpt,adu,rkbn,rkbch,rktn, &
                rktch,dualfa,prion,sclncl,acndso4,diffg(:,:,mh2so4), &
                ticgr1(:,:,:,mh2so4),ticgr2(:,:,:,mh2so4), &
                tidryr,yscale,ym3tocm3,ysdunne,pdiam,pmass,sltmw,wrat(mh2so4),dt, &
                ilga,leva)
    anucl=-gnucla/h2so4a**sxpt
    afuna=sgprt-acndso4*h2so4a+gnucla
    !
    !       upper/lower bound on equilibrated h2so4 concentration based
    !       on h2so4 mass budget with linearized nucleation term.
    !
    where (h2so4a > ytiny)
      where (afuna <= 0. )
        ctmpy=sgprt
        ctmpx=acndso4-gnucla/h2so4a
      else where
        ctmpy=sgprt-(sxpt-1.)*gnucla
        ctmpx=acndso4-sxpt*gnucla/h2so4a
      end where
    else where
      ctmpy=sgprt
      ctmpx=acndso4
    end where
    h2so4eq = h2so4a+(10.*dt)*sgprt
    where (2 + exponent(ctmpy) - exponent(ctmpx) < maxexponent(ctmpy) .and. ctmpx/=0. )
      h2so4l=min(ctmpy/ctmpx, h2so4eq)
    else where
      h2so4l=h2so4eq
    end where
    where (afuna <= 0. )
      h2so4b=max(min(h2so4l,ysec*h2so4a),yred*h2so4a)
    else where
      h2so4b=max(h2so4l,h2so4a/ysec)
    end where
    sxpt=real(int(sxpt))
    where (afuna > 0. .and. sxpt > ytiny &
        .and. 2+abs(exponent(sgprt) - exponent(anucl)) &
        < maxexponent(sgprt) .and. anucl/=0. )
      ctmp=(sgprt/anucl)**(1./sxpt)
      h2so4b=min(h2so4b,ctmp)
    end where
    h2so4b=max(h2so4b,ytiny)
    !
    !       Dunne's parameterization of nucleation at upper/lower H2SO4 conc.
    !
    call dunucl(gnuclb,h2so4b,sxpt,adu,rkbn,rkbch,rktn, &
                rktch,dualfa,prion,sclncl,acndso4,diffg(:,:,mh2so4), &
                ticgr1(:,:,:,mh2so4),ticgr2(:,:,:,mh2so4), &
                tidryr,yscale,ym3tocm3,ysdunne,pdiam,pmass,sltmw,wrat(mh2so4),dt, &
                ilga,leva)
    afunb=sgprt-acndso4*h2so4b+gnuclb
    !
    where (afuna*afunb <= 0. )
      h2so4c=.5*(h2so4a+h2so4b)
    else where (afunb > 0. )
      h2so4c=h2so4b+(h2so4b-h2so4a)
    else where (afuna < 0. )
      h2so4c=.5*h2so4a
    end where
    h2so4c=max(h2so4c,ytiny)
    atmn=exp(-10.)
    atmx=exp(10.)
    do inds=1,itern
      !
      !         Dunne's parameterization of nucleation at iteration points.
      !
      call dunucl(gnuclc,h2so4c,sxpt,adu,rkbn,rkbch,rktn, &
                  rktch,dualfa,prion,sclncl,acndso4,diffg(:,:,mh2so4), &
                  ticgr1(:,:,:,mh2so4),ticgr2(:,:,:,mh2so4), &
                  tidryr,yscale,ym3tocm3,ysdunne,pdiam,pmass,sltmw,wrat(mh2so4),dt, &
                  ilga,leva)
      afunc=sgprt-acndso4*h2so4c+gnuclc
      where (afuna*afunc <= 0. )
        h2so4b=h2so4c
        afunb=afunc
        gnuclb=gnuclc
      else where (afunb*afunc <= 0. )
        h2so4a=h2so4c
        afuna=afunc
        gnucla=gnuclc
      end where
      where (afuna*afunb <= 0. )
        h2so4c=.5*(h2so4a+h2so4b)
      else where (afunb > 0. )
        h2so4c=2.*h2so4b
      else where (afuna < 0. )
        h2so4c=.5*h2so4a
      end where
      h2so4c=max(h2so4c,ytiny)
    end do
    !
    !       fit power-law relationship to given h2so4 depletion rates,
    !        -anucl*h2so4**sxp
    !
    gnuclh=gnucla
    gnucll=gnuclb
    h2so4h=h2so4a
    h2so4l=h2so4b
    do i=1,ilga
      do k=1,leva
        if ( (2+abs(exponent(gnuclh(i,k)) - exponent(gnucll(i,k))) < maxexponent(gnuclh(i,k))) .and. (gnucll(i,k)>ytiny8) &
            .and. (2+abs(exponent(h2so4h(i,k)) - exponent(h2so4l(i,k))) < maxexponent(h2so4h(i,k))) .and. (h2so4l(i,k)>ytiny8) &
            .and. (2+abs(exponent(gnuclh(i,k)) - exponent(anucl (i,k))) < maxexponent(gnuclh(i,k))) .and. (h2so4h(i,k)>ytiny8)) &
            then
          if ( (gnuclh(i,k)/gnucll(i,k) > dble(atmn)) .and. (gnuclh(i,k)/gnucll(i,k)) < dble(atmx) .and. &
              (h2so4h(i,k)/h2so4l(i,k) > dble(atmn)) .and. (h2so4h(i,k)/h2so4l(i,k)) < dble(atmx) ) then
            sxp(i,k)   = dlog(gnuclh(i,k)/gnucll(i,k))/dlog(h2so4h(i,k)/h2so4l(i,k))
            anucl(i,k) = -gnuclh(i,k)/h2so4h(i,k)**sxp(i,k)
          else
            sxp  (i,k) = 1.
            anucl(i,k) = 0.
          end if
        else
          sxp  (i,k) = 1.
          anucl(i,k) = 0.
        end if
      end do
    end do
    !
    !        initial guess of h2so4 concentration.
    !
    ctmp=h2so4c
  end if
  !
  !-----------------------------------------------------------------------
  !     solve nucleation/condensation equation for sulfuric acid.
  !     calculate steady-state solution of the gas-to-particle
  !     conversion equation using the newton-rhapson-method (h2so4 is
  !     in fmol/m3 in the iteration). the equation accounts for production
  !     of gaseous sulfuric acid (+sgpr) and losses due to condensation
  !     onto pre-existing aerosol (-acndso4*h2so4) and nucleation of new
  !     particles (-ANUCL*H2SO4**SXP for Kulmala's parameterization
  !     and -(ANUCL+BNUCL*(H2SO4-H2SO4_REF)) for Merikanto's
  !     parameterization).
  !     production/loss rates are in fmol/m3/s. the steady-state
  !     solution (ctmp) is later on used to calculate the approximate
  !     time evolution of the h2so4 conc. according to the prognostic
  !     gas-to-particle conversion equation.
  !     initial guess of equilibrated h2so4 concentration without
  !     taking into account nucleation.
  !
  if (imeth==1) then
    where (2+abs(exponent(sgprt) - exponent(acndso4)) &
        < maxexponent(sgprt) .and. acndso4/=0. )
      ctmp=sgprt/acndso4
    else where
      ctmp=h2so4t
    end where
  end if
  !
  !     initial guess of equilibrated h2so4 concentration from weighted
  !     mean of solutions for very efficient and inefficient condensation
  !     and nucleation.
  !
  if (imeth==1 .or. imeth==3) then
    dbl1=sgprt/ylarge8
    where (anucl > max(dbl1,ytiny8) )
      dbl1=sgprt/anucl
      dbl2=1./sxp
      dbl1=dbl1**dbl2
      ctmpx=dbl1
    else where
      ctmpx=h2so4t
    end where
    ctmpmx=min(ctmp,ctmpx)
    if (imeth==1) then
      ctmp=ywg*ctmpmx
    end if
  end if
  !
  !  work variables, for subsequent calculations
  !
  term1=1.
  fmulf=fmuls/term1
  sgprt=sgprt*term1
  h2so4t=h2so4t*term1
  ctmp=ctmp*term1
  ctmpmx=ctmpmx*term1
  if (imeth==1 .or. imeth==3) then
    dbl2=term1
    dbl1=1.-sxp
    dbl3=dbl2**dbl1
    anucl=anucl*dbl3
  else if (imeth==2) then
    do inds=1,idam
      acoef(:,:,inds)=acoef(:,:,inds)*term1(:,:)
    end do
    do inds=1,ida
      ch2so4f(:,:,inds)=ch2so4(inds)*term1(:,:)
      epscf(:,:,inds)=epsc(inds)*term1(:,:)
    end do
  end if
  !
  !     iterations to find equilbrium. the initial value is returned if no
  !     condensation or nucleation. if IMETH==1, Kulmala's parameterization
  !     of nucleation is used. if imeth==2, tabulated nucleation rates
  !     (from merikanto and colleagues) are used.
  !
  if (imeth==1 .or. imeth==3) then
    do inds = 1,iter
      where (ctmp > ytiny8)
        dbl1=ctmp
        dbl2=sxp-1.
        dbl1=dbl1**dbl2
        term1=dbl1
      else where
        term1=0.
      end where
      term3=acndso4*ctmp
      term4=anucl*ctmp*term1
      term2=sgprt-term3-term4
      termx=term3+sxp*term4
      termy=term3+sxp**2*term4
      where (2+abs(exponent(termy) - exponent(termx)) &
          < maxexponent(termy) .and. termx/=0. )
        expt=termy/termx
        dbl1=max(1.+expt*term2/termx,0.)
        dbl2=1./expt
        dbl1=dbl1**dbl2
        ctmp=ctmp*dbl1
        ctmp=min(ctmp,ctmpmx)
      end where
    end do
  else
    where (acndso4 < ytiny)
      ctmp=h2so4t
    else where
      ctmp=sgprt/acndso4
    end where
    anucl=0.
    bnucl=0.
    term2=0.
    term3=0.
    term4=0.
    do inds=1,idam
      term1=acndso4+bcoef(:,:,inds)
      ctmpx=sgprt-acoef(:,:,inds)+bcoef(:,:,inds)*ch2so4f(:,:,inds)
      where (2+abs(exponent(ctmpx) - exponent(term1)) &
          < maxexponent(ctmpx) .and. term1/=0. )
        ctmpx=ctmpx/term1
      else where
        ctmpx=0.
      end where
      term5=acoef(:,:,inds)
      where (abs(ctmpx-ch2so4f(:,:,inds)) > epscf(:,:,inds) )
        term5=term5+bcoef(:,:,inds)*(ctmpx-ch2so4f(:,:,inds))
      end where
      where (ctmpx >= ch2so4f(:,:,inds) &
          .and. ctmpx <= ch2so4f(:,:,inds+1) &
          .and. abs(term5) > ytiny)
        ctmp=ctmpx
        anucl=acoef(:,:,inds)-bcoef(:,:,inds)*ch2so4f(:,:,inds)
        bnucl=bcoef(:,:,inds)
        term3=acndso4*ctmp
        term2=sgprt-term3-term5
        term4=term5
      end where
    end do
    term1=acndso4
    ctmpx=sgprt-acoef(:,:,idam) -bcoef(:,:,idam)*(ch2so4f(:,:,ida)-ch2so4f(:,:,idam))
    where (2+abs(exponent(ctmpx) - exponent(term1)) &
        < maxexponent(ctmpx) .and. term1/=0. )
      ctmpx=ctmpx/term1
    else where
      ctmpx=0.
    end where
    term5=acoef(:,:,idam)
    where (ctmpx > ch2so4f(:,:,ida) )
      term5=term5 &
               +bcoef(:,:,idam)*(ch2so4f(:,:,ida)-ch2so4f(:,:,idam))
    end where
    where (ctmpx > ch2so4f(:,:,ida) .and. abs(term5) > ytiny)
      ctmp=ctmpx
      anucl=term5
      bnucl=0.
      term3=acndso4*ctmp
      term2=sgprt-term3-term5
      term4=term5
    end where
  end if
  !
  !     boundary layer nucleation according to merikanto et al. (2009)
  !     \cite merikanto2009. the nucleation rates calculated above are replaced by the
  !     boundary layer nucleation rate (proportional to sulfuric
  !     acid concentration) if the boundary layer nucleation
  !     rate exceeds the rate calculated above (i.e. if sulfuric acid
  !     concentration is lower).
  !
  if (kblncl) then
    ccoefb=2.e-06_r8
    do il=1,ilga
      do l=1,leva
        if (l >= leva+pblts(il) ) then
          ccoef=ccoefb
        else
          ccoef=0.
        end if
        ctmpxa=sgprt(il,l)
        ctmpxb=acndso4(il,l)+ccoef
        if (2+abs(exponent(ctmpxa) - exponent(ctmpxb)) &
            < maxexponent(ctmpxa) .and.ctmpxb/=0. ) then
          ctmpxa=ctmpxa/ctmpxb
        else
          ctmpxa=0.
        end if
        if (ctmpxa < ctmp(il,l) ) then
          ctmp(il,l)=ctmpxa
          if (imeth==1 .or. imeth==3) then
            sxp(il,l)=1.
            anucl(il,l)=ccoef
            bnucl(il,l)=0.
          else
            anucl(il,l)=0.
            bnucl(il,l)=ccoef
          end if
          term3(il,l)=acndso4(il,l)*ctmpxa
          term2(il,l)=sgprt(il,l)-term3(il,l)-ccoef*ctmpxa
          term4(il,l)=ccoef*ctmpxa
        end if
      end do
    end do
  end if
  !
  !     limit equilibrium value to values which would be reached
  !     after 10 times steps at current gas-phase production rates
  !     and in the absence of condensation and nucleation.
  !
  ctmp=min(ctmp,h2so4t+(10.*dt)*sgprt)
  !
  !     relative budget error of iterative solution.
  !
  termx=0.
  term2=abs(term2)*dt
  termy=max(h2so4t,ctmp)
  where ( (term3 > ytiny8 .or. term4 > ytiny8) .and. &
      2+abs(exponent(term2) - exponent(termy)) &
      < maxexponent(term2) .and.termy/=0. ) termx=term2/termy
  if (maxval(termx) > yeps) ierr=-1
  !
  !-----------------------------------------------------------------------
  !     condensation efficiencies of condensable gases (total and sectional, dimensionless).
  !
  do k=1,ngasgp
    dbl1=-acnd(:,:,k)*dt
    dbl2=exp(dbl1)
    dgcet(:,:,k)=dbl2-1.
  end do
  do is=1,isaint
    dgce(:,:,is,:)=(ticndgp(:,:,is,:)/acnd(:,:,:))*dgcet(:,:,:)
  end do
  !
  !     concentrations of condensable gases at the surface of the particles (mol/kg).
  !
  chno3 = hno3i/whno3
  cnh3 = nh3i/wnh3
  if (isaint > 0) then
    call tdeqsfc(chno3sfc,cnh3sfc,csoapsfc, &
           chno3,cnh3,dgce,g_h_hso4,g_h2_so4,g_h_no3,g_nh4_no3, &
           t,rhoa,pimol,piph,dt,ilga,leva)
  end if
  if ( kintso4 > 0 .and. kintnh4 > 0 ) then
  !
  !     convert ammonia and nitric acid gas-phase concentrations to fmol/m3.
  !
    chno3 = chno3*rhoa*yscale
    cnh3  = cnh3*rhoa*yscale
    do is=1,isaint
      chno3sfc (:,:,is) = chno3sfc (:,:,is)*rhoa*yscale
      cnh3sfc  (:,:,is) = cnh3sfc  (:,:,is)*rhoa*yscale
    end do
    !
    !     gas concentration changes from condensation (fmol/m3)
    !
    pertcnh3t=0.
    pertchno3t=0.
    do is=1,isaint
      pertcnh3  (:,:,is) = (cnh3-cnh3sfc(:,:,is))*dgce(:,:,is,mnh3)
      pertchno3 (:,:,is) = (chno3-chno3sfc(:,:,is))*dgce(:,:,is,mhno3)
      where ( pertcnh3(:,:,is) > 0. .and. pertchno3(:,:,is) > 0. )
        pertcnh3(:,:,is) = min(pertcnh3(:,:,is),pertchno3(:,:,is))
      elsewhere ( pertcnh3(:,:,is) < 0. .and. pertchno3(:,:,is) < 0. )
        pertcnh3(:,:,is) = max(pertcnh3(:,:,is),pertchno3(:,:,is))
      elsewhere
        pertcnh3(:,:,is) = 0.
      endwhere
      pertchno3(:,:,is) = pertcnh3(:,:,is)
      pertcnh3t (:,:) = pertcnh3t(:,:) + pertcnh3(:,:,is)
      pertchno3t(:,:) = pertchno3t(:,:) + pertchno3(:,:,is)
    end do
    !
    !     scaling factors for gas concentration changes to limit condensation
    !     to avoid negative gas concentrations, if necessary (dimensionless)
    !
    pcor=1.
    do is=1,isaint
      where (pertcnh3t(:,:) < 0.)
        pcor(:,:,is)=min(pcor(:,:,is),max(min(-cnh3(:,:)/pertcnh3t(:,:),1.),0.))
      end where
      where (pertchno3t(:,:) < 0.)
        pcor(:,:,is)=min(pcor(:,:,is),max(min(-chno3(:,:)/pertchno3t(:,:),1.),0.))
      end where
    end do
  end if 
  !
  !-----------------------------------------------------------------------
  !     parameters for time-evolution of sulfuric acid and aerosol
  !     concentrations from relaxation of concentrations to equilibrium
  !     solution. calculations are based on linearization of
  !     gas-to-particle equation around equilibrium solution.
  !
  term1=ctmp
  term2=h2so4t
  effc=.5*(term1+term2)
  pertc(:,:)=h2so4t-ctmp
  plam=acndso4
  if (imeth==1 .or. imeth==3) then
    where (effc > ytiny)
      dbl1=effc
      dbl2=sxp-1.
      dbl1=dbl1**dbl2
      termy=dbl1
    else where
      termy=0.
    end where
    plam=plam+anucl*sxp*termy
  else
    plam=plam+bnucl
  end if
  expt=exp(-plam*dt)
  !
  !     time-integrated sulfuric acid concentration for condensation
  !     and nucleation calculations (sadtso4, kg/m3*sec).
  !
  term1=pertc(:,:)*(expt-1.)
  where (2+abs(exponent(term1) - exponent(plam)) &
      < maxexponent(term1) .and. plam/=0. )
    plfn=term1/plam
    sadtso4=(ctmp*dt-plfn)*fmulf
  else where
    sadtso4=(h2so4t*dt+.5*sgprt*dt**2)*fmulf
  end where
  !
  !-----------------------------------------------------------------------
  !     gas concentration changes from condensation. separate calculations are performed
  !     for sulfuric acid, ammonia, nitric acid, and organic precursor gases. it is assumed
  !     that sulfuric acid dissolves completely in the aerosol, consuming all the ammonia
  !     that is available to fully neutralize the sulfur species, if possible. any remaining
  !     ammonia in the gas phase is avaialble for condensation and production of ammonium
  !     nitrate, assuming that the ammonium nitrate chemistry can be treated separately
  !     from the sulfur compounds, i.e. without ion interactions between these species. the
  !     calculation for ammonium and nitrate are conducted assuming complete neutralization
  !     and making sure that the condensation changes do not exceed the concentrations
  !     of the initial gas concentrations.
  !
  dgcnd=0.
  sadtso4=max(sadtso4,0.)
  sadt(:,:,mh2so4)=-sadtso4
  sadt(:,:,mnh3)=0.
  sadt(:,:,mhno3)=0.
  sadt(:,:,msoap)=0.
  dcnh3=0.
  dchno3=0.
  dcsoap=0.
  do is=1,isaint
    !
    !       total sulfuric acid concentration change
    !
    termx=pertc*dgce(:,:,is,mh2so4)
    dgcnd(:,:,is,mh2so4)=termx*fmulf
    if ( kintso4 > 0 .and. kintnh4 > 0 ) then
      !
      !       ammonia concentration change associated with sulfuric acid condensation.
      !       if possible, condensation fully neutralizes the sulfate concentration changes.
      !
      where( abs(dgce(:,:,is,mh2so4)) > ytiny .and. abs(dgce(:,:,is,mnh3)) > ytiny )
        pertcx=max(cnh3-2.*pertc*dgce(:,:,is,mh2so4)/dgce(:,:,is,mnh3),0.)
        pertcx=(cnh3-pertcx)*dgce(:,:,is,mnh3)
        pertcxmax=cnh3*dgce(:,:,is,mnh3)
      else where
        pertcx=0.
        pertcxmax=0.
      end where
      !
      !       correction factor for the ammonia concentration associated with nitrate,
      !       to ensure that evaporation of ammonia does not lead to negative ammonium concentrations.
      !
      where (pertcnh3(:,:,is) > 0.)
        pcor(:,:,is)=min(pcor(:,:,is),max(min((cnh4(:,:,is)-cnh4s(:,:,is))/pertcnh3(:,:,is),1.),0.))
      end where
      !
      !       correction factor for the nitrate concentration, to ensure that evaporation of nitrate
      !       does not lead to negative nitrate concentrations.
      !   
      where (pertchno3(:,:,is) > 0.)
        pcor(:,:,is)=min(pcor(:,:,is),max(min(cno3(:,:,is)/pertchno3(:,:,is),1.),0.))
      end where
      !
      !       save the final, corrected ammonia concentration change.
      !
      dcnh3=pertcx+pcor(:,:,is)*pertcnh3(:,:,is)
      where ( dcnh3 < pertcxmax .and. pcor(:,:,is)*pertcnh3(:,:,is) < -ytiny)
        pcorx(:,:,is)=min(max((dcnh3-pertcxmax)/(pcor(:,:,is)*pertcnh3(:,:,is)),0.),1.)
      elsewhere
        pcorx(:,:,is)=1.
      endwhere
      dcnh3=pertcx+pcorx(:,:,is)*pcor(:,:,is)*pertcnh3(:,:,is)
      termx=dcnh3*wnh3/yscale
      dgcnd(:,:,is,mnh3)=dgcnd(:,:,is,mnh3)+termx
      where (abs(ticndgp(:,:,is,mnh3)) > ytiny)
        sadt(:,:,mnh3)=sadt(:,:,mnh3)+termx/ticndgp(:,:,is,mnh3)
      end where
      !
      !       save the final, corrected nitric acid concentration change.
      !   
      dchno3=pcorx(:,:,is)*pcor(:,:,is)*pertchno3(:,:,is)
      termx=dchno3*whno3/yscale
      dgcnd(:,:,is,mhno3)=dgcnd(:,:,is,mhno3)+termx
      where (abs(ticndgp(:,:,is,mhno3)) > ytiny)
        sadt(:,:,mhno3)=sadt(:,:,mhno3)+termx/ticndgp(:,:,is,mhno3)
      end where
    end if
    !
    !       save the final, corrected organic precusor gas change.
    !
    dcsoap=(soapt-csoapsfc(:,:,is))*dgce(:,:,is,msoap)
    termx=dcsoap*wsoap/yscale
    dgcnd(:,:,is,msoap)=dgcnd(:,:,is,msoap)+termx
    where (abs(ticndgp(:,:,is,msoap)) > ytiny)
      sadt(:,:,msoap)=sadt(:,:,msoap)+termx/ticndgp(:,:,is,msoap)
    end where
  end do
  do k=1,kint
    if ( pigas(k) .ne. ina ) then
       dgcnd(:,:,:,pigas(k))=dgcnd(:,:,:,pigas(k))*wrat(pigas(k))
    endif
  end do  
  !
  !     growth factor from time-integration of r*dr/dt. units: m**2.
  !     ysec is the threshold for the adjustment to time step.
  !
  term1s=0.
  term2s=0.
  do k=1,ngasgp
    do is=1,isaint
      ticgr1(:,:,is,k)=-ticgr1(:,:,is,k)*sadt(:,:,k)
      ticgr2(:,:,is,k)=-ticgr2(:,:,is,k)*sadt(:,:,k)
    end do
  end do

  ticgr1t=0.
  ticgr2t=0.
  do k=1,ngasgp
    ticgr1t(:,:,:) = ticgr1t(:,:,:) + ticgr1(:,:,:,k)
    ticgr2t(:,:,:) = ticgr2t(:,:,:) + ticgr2(:,:,:,k)
  end do
  !
  !     limit the growth/shrinkage of particles so that they do not outgrow
  !     the size sections
  !
  do is=1,isaint
    isl=max(1,is-1)
    ish=min(isaint,is+1)
    term1 = ticgr1t(:,:,is)+ticgr2t(:,:,is)*tidryr(is)
    where (term1 < 0.)
      term1 = ((tidryr(is)**2)/3.)*(exp(-3.*pidphis(isl))-1.)/term1
    elsewhere (term1 > 0.)
      term1 = ((tidryr(is)**2)/3.)*(exp(3.*pidphis(is))-1.)/term1
    elsewhere
      term1 = ylarge
    end where
    term2 = ticgr1t(:,:,is)+ticgr2t(:,:,is)*tidryr(is+1)
    where (term2 < 0.)
      term2 = ((tidryr(is+1)**2)/3.)*(exp(-3.*pidphis(is))-1.)/term2
    else where (term2 > 0.)
      term2 = ((tidryr(is+1)**2)/3.)*(exp(3.*pidphis(ish))-1.)/term2
    elsewhere
      term2 = ylarge
    end where
    term1=min(term1,term2)
    do k=1,ngasgp
      where (term1 < 1.)
        ticgr1(:,:,is,k) = term1 * ticgr1(:,:,is,k)
        ticgr2(:,:,is,k) = term1 * ticgr2(:,:,is,k)
      end where
    end do
  end do
  do k=1,ngasgp
    do is=1,isaint
      isl=max(1,is-1)
      ish=min(isaint,is+1)
      term1 = ticgr1(:,:,is,k)+ticgr2(:,:,is,k)*tidryr(is)
      where (term1 < 0.)
        term1 = ((tidryr(is)**2)/3.)*(exp(-3.*pidphis(isl))-1.)/term1
      elsewhere (term1 > 0.)
        term1 = ((tidryr(is)**2)/3.)*(exp(3.*pidphis(is))-1.)/term1
      elsewhere
        term1 = ylarge
      end where
      term2 = ticgr1(:,:,is,k)+ticgr2(:,:,is,k)*tidryr(is+1)
      where (term2 < 0.)
        term2 = ((tidryr(is+1)**2)/3.)*(exp(-3.*pidphis(is))-1.)/term2
      else where (term2 > 0.)
        term2 = ((tidryr(is+1)**2)/3.)*(exp(3.*pidphis(ish))-1.)/term2
      elsewhere
        term2 = ylarge
      end where
      term1=min(term1,term2)
      where (term1 < 1.)
        ticgr1(:,:,is,k) = term1 * ticgr1(:,:,is,k)
        ticgr2(:,:,is,k) = term1 * ticgr2(:,:,is,k)
      end where
    end do
  end do
  !
  !     link gas condensation rates to aerosol species condensation rates
  !
  do k=1,kint
    if ( pigas(k) .ne. ina ) then
      do is=1,isaint
        ticar1(:,:,is,k)=ticgr1(:,:,is,pigas(k))
        ticar2(:,:,is,k)=ticgr2(:,:,is,pigas(k))
      enddo
    else 
      ticar1(:,:,:,k)=0.
      ticar2(:,:,:,k)=0.
    endif 
  enddo
  !
  !-----------------------------------------------------------------------
  !     change in aerosol mass from nucleation (dicncl). it is assumed
  !     that the nucleation aerosol consists of ammonium sulfate.
  !     dicncl is in kg/kg below and converted to kg/kg/sec in the final output.
  !
  if (imeth==1 .or. imeth==3) then
    where (ctmp > ytiny)
      dbl1=ctmp
      dbl2=sxp
      dbl1=dbl1**dbl2
      term2=dbl1
    else where
      term2=0.
    end where
    term1=min(-fmulf*anucl*(term2*dt-sxp*termy*plfn)/rhoa,0.)
  else
    term1=min(-(fmulf*anucl*dt+bnucl*sadtso4)/rhoa,0.)
  end if
  where (sadtso4 <= ytiny) term1=0.
  dicncl=term1
  tixncl=sltscl*dicncl
  !
  !     change in aerosol number from nucleation. dinncl in 1/kg.
  !
  dinncl=-(dicncl+tixncl)/pmassin
  !
  !-----------------------------------------------------------------------
  !     change in aerosol species concentrations from condensation.
  !
  pigcnd=0.
  do k=1,kint
    if ( pigas(k) .ne. ina ) then
      picndm(:,:,k)=-sum(dgcnd(:,:,:,pigas(k)),dim=3)/rhoa(:,:)
      do is=1,isaint
        pigcnd(:,:,is,k)=-dgcnd(:,:,is,pigas(k))/rhoa(:,:)
      end do
    end if 
  end do
  !
  !     scaling factor for condensation rates. the scaled condensation rates
  !     in the aerosol mass budgets match the condensation rates that were
  !     used to determine the gas mass budgets. different approximations
  !     are used for gas and aerosol condensation calculations, requiring
  !     the scaling to ensure consistent condensation calculations.
  !
  pisclm=1.
  do is=1,isaint
    do l=1,leva
      do il=1,ilga
        do k=1,kint
          if ( pigas(k) .ne. ina .and. abs(pigcnd(il,l,is,k)) > ytiny ) then
            pisclm(il,l,is,k)=4.*ypi*piddn(il,l,is)*pin0(il,l,is) &
               *(ticar1(il,l,is,k)*sdintb(piphi0(il,l,is),pipsi(il,l,is),1., &
                                          piphiss(is),pidphis(is)) &
                +ticar2(il,l,is,k)*sdintb(piphi0(il,l,is),pipsi(il,l,is),2., &
                                          piphiss(is),pidphis(is)))
!            if (2+abs(exponent(pigcnd(il,l,is,k)) - exponent(pisclm(il,l,is,k))) &
!                 < maxexponent(pigcnd(il,l,is,k)) .and. pisclm(il,l,is,k)/=0. ) then
!              pisclm(il,l,is,k)=pigcnd(il,l,is,k)/pisclm(il,l,is,k)
!            endif
          end if
        end do 
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     particle growth due to condensation/evaporation. the following
  !     calculations provide the updated size distributions for
  !     particle number, sulfur aerosol mass, and mass of other
  !     aerosol species after the condensation step.
  !
  dirsn=0.
  dirsm=0.
  call pgrpar (tidp0l,tidp1l,tidp2l,tidp3l,tidp4l,tidp5l,tidp6l, &
               tidm1l,tidm2l,tidm3l,tidp0r,tidp1r,tidp2r,tidp3r, &
               tidp4r,tidp5r,tidp6r,tidm1r,tidm2r,tidm3r,tidp0s, &
               tidp1s,tidp2s,tidp3s,tidp4s,tidp5s,tidp6s,tidm1s, &
               tidm2s,tidm3s,tii0l,tii0r,ticar1,ticar2,pin0, &
               tidryrt,tiphist,tidphit,piphi0,pipsi,ilga,leva, &
               isaint,ierr,imodc)
  call pgrwthn(tint,dirsn,tii0l,tii0r,tidp0l,tidp0r,tidp0s, &
               pin0,ilga,leva,isaint)
  call pgrwthm(timst,dirsm,dacnd,pifrc,tii0l,tii0r, &
               tidp0l,tidp1l,tidp2l,tidp3l,tidm1l,tidm2l,tidm3l, &
               tidp0r,tidp1r,tidp2r,tidp3r,tidm1r,tidm2r,tidm3r, &
               tidp0s,tidp1s,tidp2s,tidp3s,tidm1s,tidm2s,tidm3s, &
               ticar1,ticar2,pisclm,pin0,piddn,ilga,leva,isaint)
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
  term4=0.
  pimtot=0.
  if ( krcycl ) then
    timst(:,:,isaint,:)=timst(:,:,isaint,:)+dirsm(:,:,:)
    tint(:,:,isaint)=tint(:,:,isaint)+dirsn(:,:)
    dirsm=0.
    dirsn=0.
  endif
  totm=sum(timst,dim=3)+dirsm
  totn=sum(tint ,dim=3)+dirsn
  pimtot=sum(tims ,dim=3)
  term4=term4+sum(pinum,dim=3)
  do l=1,leva
    do il=1,ilga
    !
    !       correct aerosol number concentration.
    !
       if (2+abs(exponent(term4(il,l)) - exponent(totn(il,l))) &
          < maxexponent(term4(il,l)) .and.totn(il,l)/=0. ) then
         cfn=term4(il,l)/totn(il,l)
         tint(il,l,:)=tint(il,l,:)*cfn
         dirsn(il,l)=dirsn(il,l)*cfn
       end if
     end do
  end do
  do k=1,kint
    if ( pigas(k) .ne. ina ) then
      do l=1,leva
        do il=1,ilga
        !
        !       correct aerosol species mass concentration.
        !
          term6=pimtot(il,l,k)+picndm(il,l,k)
          if (2+abs(exponent(term6) - exponent(totm(il,l,k))) &
              < maxexponent(term6) .and. totm(il,l,k)/=0. ) then
            cfm=term6/totm(il,l,k)
            timst(il,l,:,k)=timst(il,l,:,k)*cfm
            dirsm(il,l,k)=dirsm(il,l,k)*cfm
          end if
         end do
      end do
    end if
  end do
  !
  !-----------------------------------------------------------------------
  !     total aerosol mass for internally mixed aerosol species.
  !
  timt=0.
  do k=1,kint
    timt(:,:,:)=timt(:,:,:)+timst(:,:,:,k)
  end do
  !
  !     diagnose aerosol species condensation rates.
  !
  dicnd=0.
  do k=1,kint
    if ( pigas(k) .ne. ina ) then
      dicnd(:,:,k)=picndm(:,:,k)/dt
    end if
  end do
  !-----------------------------------------------------------------------
  !     gas concentration tendency.
  !
  term2=dicncl
  termx=h2so4i+sgpr*dt-picndm(:,:,kintso4)/wrat(pigas(kintso4))+term2
  !
  !     in case the new h2so4 concentration is negative, try to
  !     adjust the nucleation rate so that the result is nil.
  !
  term1=1.
  term3=-h2so4i-sgpr*dt+picndm(:,:,kintso4)/wrat(pigas(kintso4))
  where (termx < -ytiny .and. &
      2+abs(exponent(term3) - exponent(term2)) < maxexponent(term3) &
      .and.term2/=0. )
    termx=0.
    term1=term3/term2
    dicncl=term1*dicncl
    tixncl=term1*tixncl
    dinncl=term1*dinncl
  end where
  dh2so4dt=(termx-h2so4i)/dt
  if ( kintso4 > 0 .and. kintnh4 > 0 ) then
    dhno3dt = -(picndm(:,:,kintno3)/wrat(pigas(kintno3)))/dt
    dnh3dt  = -(picndm(:,:,kintnh4)/wrat(pigas(kintnh4)))/dt
  end if
  termx=soapi-picndm(:,:,kintoc)/wrat(pigas(kintoc))
  dsoapdt=(termx-soapi)/dt
  !
  !-----------------------------------------------------------------------
  !     change for smallest particles due to nucleation.
  !
  is=1
  tint (:,:,is)=tint (:,:,is)+dinncl
  dicncl=dicncl+tixncl
  timst(:,:,is,kintso4)=timst(:,:,is,kintso4)-dicncl
  timt (:,:,is)=timt (:,:,is)-dicncl
  dinncl= dinncl/dt
  dicncl=-dicncl/dt
  !
  !-----------------------------------------------------------------------
  !     tracer tendencies.
  !
  do is=1,isaint
    pidndt(:,:,is)=(tint(:,:,is)-pinum(:,:,is))/dt
    pidmdt(:,:,is)=(timt(:,:,is)-pimas(:,:,is))/dt
  end do 
  do k=1,kint
    do is=1,isaint
      where (timt(:,:,is) > ytiny)
        pidfdt(:,:,is,k)=(timst(:,:,is,k)/timt(:,:,is)-pifrc(:,:,is,k))/dt
      else where
        pidfdt(:,:,is,k)=0.
      end where
    end do 
  end do
  !
  return
end subroutine gtpcnv
