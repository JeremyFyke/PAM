!> \file
!> \brief Gas-to-particle conversion for sea salt.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine gtss (dso4dt,dsoadt,peddn,pen0,penum,pephi0,pepsi, &
                        pewetrc,t,p,rhoa,h2so4i,soapi,sgpr,ogpr,dt, &
                        ilga,leva,cnds,cndo)
  !
  use sdparm, only : aextf,iexss,isaext,isextss,kextss,ngasgp,mh2so4,wso4,wh2so4, &
                         pedphis,pephiss,r0,wamsul,wh2so4,ylarge,ysec,ysmall,ytiny8
  use fpdef,  only : r8
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in) :: dt !<
  real, intent(out), dimension(ilga,leva) :: dso4dt !< Gas-phase sulphuric acid (H2SO4) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva) :: dsoadt !< Gas-phase soa aerosol prrecursor (SOAP) tendency \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva) :: cndo !< SOA precursor gas condensation rate \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilga,leva) :: cnds !< (NH4)2SO4 condensation rate \f$[kg/kg/sec]\f$
  real, intent(in), dimension(ilga,leva) :: sgpr !< Gas-phase production rate of H2SO4 \f$[kg/kg/sec]\fi$
  real, intent(in), dimension(ilga,leva) :: ogpr !< Gas-phase production rate of SOA precursor gases \f$[kg/kg/sec]\f$
  real, intent(in), dimension(ilga,leva) :: t !< Air temperature \f$ [K]\f$
  real, intent(in), dimension(ilga,leva) :: p !< Air pressure \f$[Pa]\f$
  real, intent(in), dimension(ilga,leva) :: rhoa !< Air density \f$[kg/m3]\f$
  real, intent(in), dimension(ilga,leva) :: h2so4i !< Initial H2SO4 mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva) :: soapi !< Initial SOA precursor mixing ratio \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !< (Dry) density for externally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
  !< amplitude) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: penum !< Aerosol number concentration for externally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
  !< width), ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
  !< mode size) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pewetrc !< Total/wet paricle radius \f$[m]\f$, ext. mixture
  !
  !     internal work variables
  !
  integer, parameter :: ngasgpe = 1
  real(r8), dimension(ilga,leva,isextss) :: tecndgp !<
  real, dimension(ilga,leva,isextss) :: tewetrc !<
  real, dimension(ilga,leva,isextss) :: teddn !<
  real, dimension(ilga,leva,isextss) :: tecgr1 !<
  real, dimension(ilga,leva,isextss) :: tecgr2 !<
  real, dimension(ilga,leva,isextss) :: ten0 !<
  real, dimension(ilga,leva,isextss) :: tephi0 !<
  real, dimension(ilga,leva,isextss) :: tepsi !<
  real, dimension(ilga,leva,isextss) :: tedphit !<
  real, dimension(ilga,leva,isextss) :: tephist !<
  real, dimension(ilga,leva,isextss) :: tedccs !<
  real, dimension(ilga,leva,isextss) :: tedcco !<
  real, dimension(ilga,leva,isextss) :: ten !<
  real(r8), dimension(ilga,leva) :: dbl1 !<
  real(r8), dimension(ilga,leva) :: dbl2 !<
  real(r8), dimension(ilga,leva) :: acnd !<
  real, dimension(ilga,leva) :: plfn !<
  real, dimension(ilga,leva) :: cndms !<
  real, dimension(ilga,leva) :: cndmsx !<
  real, dimension(ilga,leva) :: termx !<
  real, dimension(ilga,leva) :: term2 !<
  real, dimension(ilga,leva) :: plam !<
  real, dimension(ilga,leva) :: pertc !<
  real, dimension(ilga,leva) :: expt !<
  real, dimension(ilga,leva) :: sadts !<
  real, dimension(ilga,leva) :: sadto !<
  real, dimension(ilga,leva) :: ctmps !<
  real, dimension(ilga,leva) :: ctmpo !<
  real, dimension(ilga,leva) :: cndmo !<
  real, dimension(ilga,leva) :: cndmox !<
  real, dimension(isextss+1) :: tedryr !<
  real, dimension(isextss) :: tedryrc !<
  !
  real(r8), dimension(ilga,leva,ngasgp) :: diffgt
  real(r8), dimension(ilga,leva,ngasgpe) :: diffg
  real, dimension(ilga,leva,ngasgp) :: frpt
  real, dimension(ilga,leva,ngasgpe) :: frp
  real, dimension(ngasgpe) :: wrat !<
  integer :: is !<
  !
  !     temporary aerosol fields for sea salt aerosol for dry
  !     and wet particle sizes for externally mixed aerosol type.
  !
  if (kextss > 0) then
    do is=1,isextss
      tewetrc(:,:,is)=pewetrc(:,:,iexss(is))
      ten    (:,:,is)=penum  (:,:,iexss(is))
      teddn  (:,:,is)=peddn  (:,:,iexss(is))
      ten0   (:,:,is)=pen0   (:,:,iexss(is))
      tephi0 (:,:,is)=pephi0 (:,:,iexss(is))
      tepsi  (:,:,is)=pepsi  (:,:,iexss(is))
      tedphit(:,:,is)=pedphis(iexss(is))
      tephist(:,:,is)=pephiss(iexss(is))
      tedryrc(is)=aextf%tp(kextss)%dryrc(is)
      tedryr(is)=aextf%tp(kextss)%dryr(is)%vl
    end do
    tedryr(isextss+1)=aextf%tp(kextss)%dryr(isextss)%vr
  end if
  !
  !-----------------------------------------------------------------------
  !     gas diffusivity, mean free path, and rate coefficients for
  !     condensation onto pre-existing aerosol (cndgp, in 1/s).
  !
  call gasdiff(diffgt,frpt,t,p,leva,ilga,ngasgp)
  !
  !     condensation rate scaling factors, given as ratio of the molecular
  !     weight of the aerosol species over the weight of the gas which
  !     leads to the formation of the aerosol species.
  !
  wrat(1)=wso4/wh2so4
  diffg(:,:,1)=diffgt(:,:,mh2so4)
  frp(:,:,1)=frpt(:,:,mh2so4)
  acnd=0.
  if (isextss > 0) then
    call grwtrm(tecndgp,tecgr1,tecgr2,ten0,ten,tewetrc, &
                    tedryrc,tedryr,teddn,tephi0,tepsi,tephist,tedphit, &
                    frp,diffg,wrat,rhoa,leva,ilga,ngasgpe,isextss)
    acnd=acnd+sum(tecndgp,dim=3)
  end if
  !
  !-----------------------------------------------------------------------
  !     parameters for time-evolution of gas concentrations
  !     to equilibrium solution (ctmp).
  !
  ctmps=sgpr/max(acnd,ytiny8)
  ctmpo=ogpr/max(acnd,ytiny8)
  plam=acnd
  dbl1=-plam*dt
  dbl2=exp(dbl1)
  expt=dbl2
  !
  !     time-integrated h2so4 concentration (sadts).
  !
  pertc=h2so4i-ctmps
  term2=pertc*(expt-1.)
  where (2+abs(exponent(term2) - exponent(plam)) &
      < maxexponent(term2) .and. plam/=0. )
    plfn=term2/plam
    sadts=ctmps*dt-plfn
  else where
    sadts=h2so4i*dt+.5*sgpr*dt**2
  end where
  sadts=max(sadts,0.)
  !
  !     time-integrated soa concentration (sadto).
  !
  pertc=soapi-ctmpo
  term2=pertc*(expt-1.)
  where (2+abs(exponent(term2) - exponent(plam)) &
      < maxexponent(term2) .and. plam/=0. )
    plfn=term2/plam
    sadto=ctmpo*dt-plfn
  else where
    sadto=soapi*dt+.5*ogpr*dt**2
  end where
  sadto=max(sadto,0.)
  !
  !-----------------------------------------------------------------------
  !     change in gas concentration from condensation.
  !
  do is=1,isextss
    tedccs(:,:,is)=-tecndgp(:,:,is)*sadts(:,:)/rhoa(:,:)
    tedcco(:,:,is)=-tecndgp(:,:,is)*sadto(:,:)/rhoa(:,:)
  end do
  !
  !     diagnose condensation rates.
  !
  cnds=0.
  cndms=0.
  if (isextss > 0) then
    termx=sum(tedccs,dim=3)
    cndms=cndms+termx
    cnds=cnds-termx/dt
  end if
  cndo=0.
  cndmo=0.
  if (isextss > 0) then
    termx=sum(tedcco,dim=3)
    cndmo=cndmo+termx
    cndo=cndo-termx/dt
  end if
  !
  !     adjust condensation rates to make sure that truncation errors
  !     in calculations of condensation rates do not lead to any
  !     negative gas concentrations.
  !
  cndmsx=-h2so4i-sgpr*dt
  where (cndms < cndmsx .and. 2+abs(exponent(cndmsx) - exponent(cndms)) &
      < maxexponent(cndmsx) .and. cndms/=0. )
    termx=cndmsx/cndms
    cndms=cndmsx
    cnds=cnds*termx
  end where
  cndmox=-soapi-ogpr*dt
  where (cndmo < cndmox .and. 2+abs(exponent(cndmox) - exponent(cndmo)) &
      < maxexponent(cndmox) .and. cndmo/=0. )
    termx=cndmox/cndmo
    cndmo=cndmox
    cndo=cndo*termx
  end where
  !
  !-----------------------------------------------------------------------
  !     gas tendencies.
  !
  dso4dt=(sgpr*dt+cndms)/dt
  dsoadt=(ogpr*dt+cndmo)/dt
  !
  return
end subroutine gtss
!
!> \file
!! \subsection ssec_details Details
!! PRIMARY INPUT/OUTPUT VARIABLES (ARGUMENT LIST):
!! |In/Out | Name   | Details                                                  |
!! |:------|:-------|:---------------------------------------------------------|
!! | O     | DSO4DT |  GAS-PHASE SULPHURIC ACID (H2SO4) TENDENCY (KG/KG/SEC)|
!! | O     | DSOADT |  GAS-PHASE SOA AEROSOL PRRECURSOR (SOAP) TENDENCY (KG/KG/SEC)|
!! | O     | CNDO   |  SOA PRECURSOR GAS CONDENSATION RATE (KG/KG/SEC)|
!! | O     | CNDS   |  (NH4)2SO4 CONDENSATION RATE (KG/KG/SEC)|
!! | I     | DT     |  TIME STEP (SEC)|
!! | I     | H2SO4I |  INITIAL H2SO4 MIXING RATIO (KG/KG)|
!! | I     | ILGA   |  NUMBER OF GRID POINTS IN HORIZONTAL DIRECTION|
!! | I     | LEVA   |  NUMBER OF GRID POINTA IN VERTICAL DIRECTION|
!! | I     | OGPR   |  GAS-PHASE PRODUCTION RATE OF SOA PRECURSOR GASES (KG/KG/SEC)|
!! | I     | PEDDN  |  DENSITY OF DRY AEROSOL PARTICLE (KG/M3), EXT. MIXTURE|
!! | I     | PEN0   |  1ST PLA SIZE DISTRIBUTION PARAMETER (AMPLITUDE), EXT. MIXTURE|
!! | I     | PENUM  |  AEROSOL NUMBER CONCENTRATION (1/KG), EXT. MIXTURE|
!! | I     | PEPHI0 |  3RD PLA SIZE DISTRIBUTION PARAMETER (MODE SIZE), EXT. MIXTURE|
!! | I     | PEPSI  |  2ND PLA SIZE DISTRIBUTION PARAMETER (WIDTH), EXT. MIXTURE|
!! | I     | PEWETRC|  TOTAL/WET PARICLE RADIUS (M), EXT. MIXTURE|
!! | I     | RHOA   |  AIR DENSITY (KG/M3)|
!! | I     | SGPR   |  GAS-PHASE PRODUCTION RATE OF H2SO4 (KG/KG/SEC)|
!! | I     | SOAPI  |  INITIAL SOA PRECURSOR GAS MIXING RATIO (KG/KG)|
!! | I     | T      |  AIR TEMPERATURE (K)|
!! SECONDARY INPUT/OUTPUT VARIABLES (VIA MODULES AND COMMON BLOCKS):
!! |In/Out | Name                  | Details                                                  |
!! |:------|:----------------------|:---------------------------------------------------------|
!! | I     | AEXTF%TP(:)%DRYRC(:)  | DRY PARTICLE RADIUS IN SECTION CENTRE (M), EXT. MIXTURE|
!! | I     | AEXTF%TP(:)%DRYR(:)%VL| LOWER DRY PARTICLE RADIUS FOR EACH SECTION (M), EXT. MIXTURE|
!! | I     | AEXTF%TP(:)%DRYR(:)%VR| UPPER DRY PARTICLE RADIUS FOR EACH SECTION (M), EXT. MIXTURE|
!! | I     | IEXSS                 | AEROSOL TRACER INDEX FOR SEA SALT EXT. MIXTURE|
!! | I     | ISAEXT                | NUMBER OF AEROSOL TRACERS, EXT. MIXTURE|
!! | I     | ISEXTSS               | NUMBER OF SECTIONS FOR SEA SALT AEROSOL, EXT. MIXTURE|
!! | I     | KEXTSS                | SPECIES INDEX FOR SEA SALT AEROSOL, EXT. MIXTURE|
!! | I     | PEDPHIS               | SECTION WIDTH, EXT. MIXTURE|
!! | I     | PEPHISS               | LOWER DRY PARTICLE SIZE (=LOG(R/R0)), EXT. MIXTURE|
!! | I     | YLARGE                | LARGE NUMBER|
!! | I     | YSEC                  | SECURITY PARAMETER FOR ADJUSTMENT OF TIMESTEP|
!! | I     | YSMALL                | SMALL NUMBER|
!! | I     | YTINY                 | SMALLEST VALID NUMBER|
