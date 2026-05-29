!> \file
!> \brief Diagnostic aerosol parameters for radiation and other model
!>       components external to PAM
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine pamd(trac,ta,rha,pha,ssld,ress,vess,mdld,remd,vemd,      &
                      bcld,rebc,vebc,ocld,reoc,veoc,amld,ream,veam, &
                      fr1,fr2,so4ldi,reso4i,veso4i,fr1so4i,fr2so4i, &
                      bcldi,rebci,vebci,fr1bci,fr2bci,ocldi,reoci,  &
                      veoci,fr1oci,fr2oci,xifrc,mr2p5,mr10,         &
                      mr2p5d,mr10d,pm2p5,pm10,pm2p5d,pm10d,         &
                      dpa,clda,rmua,tnss,tnmd,tnia,tmss,tmmd,tmoc,  &
                      tmbc,tmsp,snss,snmd,snia,smss,smmd,smoc,smbc, &
                      smsp,siwh,sewh,sdnu,sdma,sdac,sdco,sssn,smdn, &
                      sian,sssm,smdm,sewm,ssum,socm,sbcm,siwm,sdvl, &
                      dt,leva,ilga,rtstep,radfrc)
  !
  use sdparm, only : aextf,aintf,ibcs,iinbc,iinoc,iinso4,iocs, &
                         isaext,isaint, &
                         isintbc,isintoc,isintso4,iso4s,itbc,itoc,itso4, &
                         kext,kextbc,kextmd,kextoc,kextss, &
                         kint,kints,kintbc,kintoc,kintso4, &
                         ntract,pedphis,pedryrc,pephiss,pidphis,pidryrc,piphiss, &
                         sextf,yna,ina
  use sdphys, only : grav,rgas
  use compar, only : isdiag,isdnum,kxtra1,kxtra2
  use nm2par, only : nm2par0, saltcmp
  !
  implicit none
  !
  !     * pam input variables.
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  logical, intent(in) :: radfrc !< Flag for calculation of radiative forcing
  logical, intent(in) :: rtstep !< Flag for radiative transfer model step
  real,    intent(in) :: dt     !< Time step
  real, intent(in), dimension(ilga) :: clda !< cloud fraction
  real, intent(in), dimension(ilga) :: rmua !< Solar zenith angle
  real, intent(in), dimension(ilga,leva) :: ta  !< Air temperature \f$[K]\f$
  real, intent(in), dimension(ilga,leva) :: rha !< Relative humidity for clear sky conditions
  real, intent(in), dimension(ilga,leva) :: dpa !< Difference in air pressure between bottom and top of grid cell \f$[Pa]\f$
  real, intent(in), dimension(ilga,leva) :: pha !< Pressure \f$[Pa]\f$
  real, intent(in), dimension(ilga,leva,ntract) :: trac !< Tracer array
  !
  !     * pam output variables.
  !
  real, intent(out), dimension(ilga,leva) :: ssld !< Sea salt aerosol mass loading for each layer
  real, intent(out), dimension(ilga,leva) :: ress !< Sea salt effective radius
  real, intent(out), dimension(ilga,leva) :: vess !< Sea salt effective variance
  real, intent(out), dimension(ilga,leva) :: mdld !< Dust aerosol mass loading for each layer
  real, intent(out), dimension(ilga,leva) :: remd !< Dust effective radius
  real, intent(out), dimension(ilga,leva) :: vemd !< Dust effective variance
  real, intent(out), dimension(ilga,leva) :: amld !< Sulfate aerosol mass loading for each layer
  real, intent(out), dimension(ilga,leva) :: ream !< Sulfate effective radius
  real, intent(out), dimension(ilga,leva) :: veam !< Sulfate carbon effective variance
  real, intent(out), dimension(ilga,leva) :: bcld !< Black carbon aerosol mass loading for each layer
  real, intent(out), dimension(ilga,leva) :: rebc !< Black carbon effective radius
  real, intent(out), dimension(ilga,leva) :: vebc !< Black carbon effective variance
  real, intent(out), dimension(ilga,leva) :: ocld !< Organic carbon aerosol mass loading for each layer
  real, intent(out), dimension(ilga,leva) :: reoc !< Organic carbon effective radius
  real, intent(out), dimension(ilga,leva) :: veoc !< Organic carbon effective variance
  real, intent(out), dimension(ilga,leva) :: fr1  !< Mass fraction 1
  real, intent(out), dimension(ilga,leva) :: fr2  !< Mass fraction 2
  real, intent(out), dimension(ilga,leva) :: so4ldi  !< Load of sulphate in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: reso4i  !< Effective radius of sulphate in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: veso4i  !< Effective variance of sulphate in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: fr1so4i !< Mass fraction 1 for internally mixed sulphate
  real, intent(out), dimension(ilga,leva) :: fr2so4i !< Mass fraction 2 for internally mixed sulphate
  real, intent(out), dimension(ilga,leva) :: bcldi   !< Load of black carbon in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: rebci   !< Effective radius of black carbon in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: vebci   !< Effective variance of black carbon in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: fr1bci  !< Mass fraction 1 for internally mixed black carbon
  real, intent(out), dimension(ilga,leva) :: fr2bci  !< Mass fraction 2 for internally mixed black carbon
  real, intent(out), dimension(ilga,leva) :: ocldi   !< Load of organic carbon in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: reoci   !< Effective radius of organic carbon in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: veoci   !< Effective variance of organic carbon in internally mixed aerosol
  real, intent(out), dimension(ilga,leva) :: fr1oci  !< Mass fraction 1 for internally mixed organic carbon
  real, intent(out), dimension(ilga,leva) :: fr2oci  !< Mass fraction 2 for internally mixed organic carbon
  real, intent(out), dimension(ilga,leva,isaint) :: xifrc !<
  real, intent(out), dimension(ilga,leva,kext+kint) :: mr2p5  !< Wet particulate matter mass mixing ratio for diameter > 2.5 um [kg/kg]
  real, intent(out), dimension(ilga,leva,kext+kint) :: mr10   !< Wet particulate matter mass mixing ratio for diameter > 10 um [kg/kg]
  real, intent(out), dimension(ilga,leva,kext+kint) :: mr2p5d !< Dried particulate matter mass mixing ratio for diameter > 2.5 um [kg/kg]
  real, intent(out), dimension(ilga,leva,kext+kint) :: mr10d  !< Dried particulate matter mass mixing ratio for diameter > 10 um [kg/kg]
  real, intent(out), dimension(ilga,leva,kext+kint) :: pm2p5  !< Wet particulate matter conc. for diameter > 2.5 um [kg/m3]
  real, intent(out), dimension(ilga,leva,kext+kint) :: pm10   !< Wet particulate matter conc. for diameter > 10 um [kg/m3]
  real, intent(out), dimension(ilga,leva,kext+kint) :: pm2p5d !< Dried particulate matter conc. for diameter > 2.5 um [kg/m3]
  real, intent(out), dimension(ilga,leva,kext+kint) :: pm10d  !< Dried particulate matter conc. for diameter > 10 um [kg/m3]
  real, intent(out), dimension(ilga,leva,isdnum) :: sdnu !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sdma !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sdac !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sdco !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sssn !<
  real, intent(out), dimension(ilga,leva,isdnum) :: smdn !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sian !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sssm !<
  real, intent(out), dimension(ilga,leva,isdnum) :: smdm !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sewm !<
  real, intent(out), dimension(ilga,leva,isdnum) :: ssum !<
  real, intent(out), dimension(ilga,leva,isdnum) :: socm !<
  real, intent(out), dimension(ilga,leva,isdnum) :: sbcm !<
  real, intent(out), dimension(ilga,leva,isdnum) :: siwm !<
  real, intent(out), dimension(ilga)        :: tnmd !<
  real, intent(out), dimension(ilga)        :: tnia !<
  real, intent(out), dimension(ilga)        :: tmss !<
  real, intent(out), dimension(ilga)        :: tnss !<
  real, intent(out), dimension(ilga)        :: tmmd !<
  real, intent(out), dimension(ilga)        :: tmoc !<
  real, intent(out), dimension(ilga)        :: tmbc !<
  real, intent(out), dimension(ilga)        :: tmsp !<
  real, intent(out), dimension(ilga,isdnum) :: snss !<
  real, intent(out), dimension(ilga,isdnum) :: snmd !<
  real, intent(out), dimension(ilga,isdnum) :: snia !<
  real, intent(out), dimension(ilga,isdnum) :: smss !<
  real, intent(out), dimension(ilga,isdnum) :: smmd !<
  real, intent(out), dimension(ilga,isdnum) :: smoc !<
  real, intent(out), dimension(ilga,isdnum) :: smbc !<
  real, intent(out), dimension(ilga,isdnum) :: smsp !<
  real, intent(out), dimension(ilga,isdnum) :: siwh !<
  real, intent(out), dimension(ilga,isdnum) :: sewh !<
  real, intent(out), dimension(ilga,isdiag) :: sdvl !<
  !
  !     * work arrays.
  !
  real, dimension(ilga,leva,isaint,kints) :: pimol !< Species molality \f$[mol/kg^3]\f$, internal mixture
  real, dimension(ilga,leva,isaext) :: pedphi0 !< Dry particle radius in the centres of the size sections for externally mixed aerosol \f$[m]\f$
  real, dimension(ilga,leva,isaext) :: pephis0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections for externally mixed aerosol
  real, dimension(ilga,leva,isaext) :: peddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, dimension(ilga,leva,isaint) :: pidphi0 !< Dry particle radius in the centres of the size sections for internally mixed aerosol \f$[m]\f$
  real, dimension(ilga,leva,isaint) :: piphis0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections for internally mixed aerosol
  real, dimension(ilga,leva,isaint) :: piddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, dimension(ilga,leva,isaext) :: peddnis !< Density of insoluble material for externally mixed aerosol types \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isaext) :: peddnsl !< Dry particle densities (externally mixed aerosols) for soluble aerosol \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isaext) :: penuio !< Number of ions in solution for externally mixed aerosol
  real, dimension(ilga,leva,isaext) :: pemolw !< Molecular weight of ions in solution for externally mixed aerosol types \f$[kg/mol]\f$
  real, dimension(ilga,leva,isaext) :: pekappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, dimension(ilga,leva,isaext) :: peepsm !< Fraction of soluble mass for externally mixed aerosol types
  real, dimension(ilga,leva,isaext) :: pewetrc !< Radius for wet externally mixed aerosol particles
  real, dimension(ilga,leva,isaint) :: piddnis !< Dry particle densities (internally mixed aerosols) for insoluble aerosol fractions \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isaint) :: piddnsl !< Dry particle densities (internally mixed aerosols) for soluble aerosol fractions \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isaint) :: pinuio !< Number of ions in solution for internally mixed aerosol
  real, dimension(ilga,leva,isaint) :: pimolw !< Molecular weight of ions in solution for internally mixed aerosol types \f$[kg/mol]\f$
  real, dimension(ilga,leva,isaint) :: pikappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, dimension(ilga,leva,isaint) :: piepsm !< Fraction of soluble mass for internally mixed aerosol types
  real, dimension(ilga,leva,isaint) :: piwetrc !<
  real, dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
  real, dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture
  real, dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
  real, dimension(ilga,leva,isaext) :: penum !< Aerosol number concentration for externally mixed aerosol \f$[1/kg]\f$
  real, dimension(ilga,leva,isaext) :: pemas !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
  real, dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
  real, dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
  real, dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
  real, dimension(ilga,leva,isaint) :: pinum !< Aerosol number concentration for internally mixed aerosol \f$[1/kg]\f$
  real, dimension(ilga,leva,isaint) :: pimas !< Aerosol (dry) mass concentration for internally mixed aerosol \f$[kg/kg]\f$
  real, dimension(ilga,leva,isaint) :: pidmdt !<
  real, dimension(ilga,leva,isaint) :: pidndt !<
  real, dimension(ilga,leva,isaint) :: tiddn !<
  real, dimension(ilga,leva,isaint) :: tin0 !<
  real, dimension(ilga,leva,isaint) :: tiphi0 !<
  real, dimension(ilga,leva,isaint) :: tipsi !<
  real, dimension(ilga,leva,isaint) :: tiwetrc !<
  real, dimension(ilga,leva,isaint) :: tinum !<
  real, dimension(ilga,leva,isaint) :: timas !<
  real, dimension(ilga,leva,isaext,kext) :: pefrc !<
  real, dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  real, dimension(ilga,leva,isaint,kints) :: pifrcs !< Salt mass fraction
  real, dimension(ilga,leva,isaint,kint) :: pidfdt !<
  real, dimension(ilga,leva,isaint,kint) :: tifrc !<
  real, dimension(ilga,leva,kext) :: pere !<
  real, dimension(ilga,leva,kext) :: peve !<
  real, dimension(ilga,leva,kext) :: peload !<
  real, dimension(ilga,leva)   :: pire !<
  real, dimension(ilga,leva)   :: pive !<
  real, dimension(ilga,leva)   :: vitrm !< Pressure in \f$kg/m^2\f$
  real, dimension(ilga,leva,kint) :: dirsm !<
  real, dimension(ilga,leva)   :: dirsn !<
  real, dimension(ilga,leva)   :: rhoa !< Air density \f$[kg/m^3]\f$
  real, dimension(ilga,leva)   :: rhat !<
  integer, parameter :: ispm = 2 !< number of particle size cutoffs (2 for PM2.5, PM10)
  real, dimension(ispm) :: radc  !< cutoff radii for PM
  real, dimension(ilga,leva,kint,ispm)   :: fmmri   !< wet PM MMR, internally mixed
  real, dimension(ilga,leva,kint,ispm)   :: fmmre   !< wet PM MMR, externally mixed
  real, dimension(ilga,leva,kint,ispm)   :: fmmrdi  !< dry PM MMR, internally mixed
  real, dimension(ilga,leva,kint,ispm)   :: fmmrde  !< dry PM MMR, externally mixed
  real, dimension(ilga,leva,kint,ispm)   :: fconci  !< wet PM conc, internally mixed
  real, dimension(ilga,leva,kint,ispm)   :: fconcdi !< dry PM conc, internally mixed
  real, dimension(ilga,leva,kext,ispm)   :: fconce  !< wet PM conc, externally mixed
  real, dimension(ilga,leva,kext,ispm)   :: fconcde !< dry PM conc, externally mixed
  real, dimension(ilga,isdiag) :: vvol !<
  real, dimension(ilga,leva,isdnum,kext+1) :: fnumo !<
  real, dimension(ilga,leva,isdnum,kext+kint+2) :: fmaso !<
  integer, dimension(kint) :: kintrmv !< Tracer index of aerosol species to be removed
  character(len=70) :: cname !<
  integer :: is !<
  integer :: kx !<
  integer :: ist !<
  integer :: imlin !<
  integer :: isd !<
  integer :: l !<
  integer :: il !<
  integer :: ierr !<
  integer :: ikf !<
  integer :: kxx !<
  real :: xrtmp !<
  real :: rads !<
  real :: rade !<
  real :: drx !<
  !
  !-----------------------------------------------------------------------
  !     * aerosol size information.
  !
  do is=1,isaext
    pedphi0(:,:,is)=pedphis(is)
    pephis0(:,:,is)=pephiss(is)
  end do
  do is=1,isaint
    pidphi0(:,:,is)=pidphis(is)
    piphis0(:,:,is)=piphiss(is)
  end do
  !
  !     * dry particle densities for externally mixed aerosol types.
  !
  do is=1,isaext
    kx=sextf%isaer(is)%ityp
    peddn  (:,:,is)=aextf%tp(kx)%dens
  end do
  !
  !     * initialize dry particle densities for internally mixed
  !     * aerosol types. the densities are later calculated as a
  !     * function of aerosol mass.
  !
  do is=1,isaint
    piddn  (:,:,is)=yna
  end do
  !
  !-----------------------------------------------------------------------
  !     extract pla aerosol number and mass concentrations from basic
  !     tracer arrays in the gcm. calculate total mass and mass fractions
  !     for internally mixed types of aerosol.
  !
  call trc2nm (trac,penum,pemas,pinum,pimas,pifrc,ilga,leva)
  if (isaint > 0) then
    call saltcmp(pifrcs,pifrc,ilga,leva,xifrc)
  end if
  !
  !-----------------------------------------------------------------------
  !     update density (internal mixture) and pla parameters.
  !
  call nm2par0 (pin0,piphi0,pipsi,piphis0,pidphi0,piddn,pinum,pimas,pifrcs, &
                   ilga,leva, &
                   pen0,pephi0,pepsi,pephis0,pedphi0,penum,pemas,peddn)
  !
  !-----------------------------------------------------------------------
  !     * aerosol radiative properties for externally mixed aerosol species.
  !
  if (rtstep) then
    ssld=0.
    ress=0.
    vess=0.
    mdld=0.
    remd=0.
    vemd=0.
    bcld=0.
    rebc=0.
    vebc=0.
    ocld=0.
    reoc=0.
    veoc=0.
    if (kext > 0) then
      do is=1,isaext
        pewetrc(:,:,is)=pedryrc(is)
      end do
      call radpare(penum,pemas,pen0,pephi0,pepsi,pephis0,pedphi0, &
                       pewetrc,peddn,pere,peve,peload, &
                       ilga,leva)
      if (kextss > 0) then
        ssld=peload(:,:,kextss)
        !! !!
        ! id  oaerrad
        !        ssld=0.
        ress=pere(:,:,kextss)
        vess=peve(:,:,kextss)
      end if
      if (kextmd > 0) then
        mdld=peload(:,:,kextmd)
        !! !!
        ! id  oaerrad
        !        mdld=0.
        remd=pere(:,:,kextmd)
        vemd=peve(:,:,kextmd)
      end if
      if (kextbc > 0) then
        bcld=peload(:,:,kextbc)
        !! !!
        ! id  oaerrad
        !        bcld=0.
        rebc=pere(:,:,kextbc)
        vebc=peve(:,:,kextbc)
      end if
      if (kextoc > 0) then
        ocld=peload(:,:,kextoc)
        !! !!
        ! id  oaerrad
        !        ocld=0.
        reoc=pere(:,:,kextoc)
        veoc=peve(:,:,kextoc)
      end if
    end if
    !
    !-----------------------------------------------------------------------
    !     * aerosol radiative properties for internally mixed aerosol species.
    !
    if (kint > 0) then
      do is=1,isaint
        piwetrc(:,:,is)=pidryrc(is)
      end do
      !! !!
      ! id  oaerrad
      !        amld=0.
      call radpari(pinum,pimas,pin0,piphi0,pipsi,piphis0,pidphi0, &
                       piwetrc,piddn,ream,veam,amld, &
                       pifrc,fr1,fr2,ilga,leva)
    else
      fr1=1.
      fr2=0.
      amld=0.
      ream=0.
      veam=0.
    end if
  end if
  !
  !-----------------------------------------------------------------------
  !     * size distributions for internally mixed aerosol with
  !     * components removed (for calculation of radiative forcings).
  !
  if (radfrc) then
    kintrmv=ina
    if (kintso4 > 0) then
      kintrmv(kintso4)=1  
      call extacmp (pidndt,pidmdt,pidfdt,pifrc,piddn,pimas,pin0,pinum,piphi0,pipsi, &
                    kintrmv,dt,ilga,leva,dirsn,dirsm,ierr)
      tinum=max(pinum+pidndt*dt,0.)
      timas=max(pimas+pidmdt*dt,0.)
      tifrc=max(pifrc+pidfdt*dt,0.)
      call nm2par0(tin0,tiphi0,tipsi,piphis0,pidphi0,tiddn, &
                       tinum,timas,tifrc,ilga,leva)
      do is=1,isaint
        tiwetrc(:,:,is)=pidryrc(is)
      end do
      call radpari(tinum,timas,tin0,tiphi0,tipsi,piphis0,pidphi0, &
                       tiwetrc,tiddn,reso4i,veso4i,so4ldi, &
                       tifrc,fr1so4i,fr2so4i,ilga,leva)
    else
      so4ldi=0.
      reso4i=0.
      veso4i=0.
      fr1so4i=0.
      fr2so4i=0.
    end if
    kintrmv=ina
    if (kintoc > 0) then
      kintrmv(kintoc)=1  
      call extacmp (pidndt,pidmdt,pidfdt,pifrc,piddn,pimas,pin0,pinum,piphi0,pipsi, &
                    kintrmv,dt,ilga,leva,dirsn,dirsm,ierr)
      tinum=max(pinum+pidndt*dt,0.)
      timas=max(pimas+pidmdt*dt,0.)
      tifrc=max(pifrc+pidfdt*dt,0.)
      call nm2par0(tin0,tiphi0,tipsi,piphis0,pidphi0,tiddn, &
                      tinum,timas,tifrc,ilga,leva)
      do is=1,isaint
        tiwetrc(:,:,is)=pidryrc(is)
      end do
      call radpari(tinum,timas,tin0,tiphi0,tipsi,piphis0,pidphi0, &
                       tiwetrc,tiddn,reoci,veoci,ocldi, &
                       tifrc,fr1oci,fr2oci,ilga,leva)
    else
      ocldi=0.
      reoci=0.
      veoci=0.
      fr1oci=0.
      fr2oci=0.
    end if
    kintrmv=ina
    if (kintbc > 0) then
      kintrmv(kintbc)=1  
      call extacmp (pidndt,pidmdt,pidfdt,pifrc,piddn,pimas,pin0,pinum,piphi0,pipsi, &
                    kintrmv,dt,ilga,leva,dirsn,dirsm,ierr)
      tinum=max(pinum+pidndt*dt,0.)
      timas=max(pimas+pidmdt*dt,0.)
      tifrc=max(pifrc+pidfdt*dt,0.)
      call nm2par0(tin0,tiphi0,tipsi,piphis0,pidphi0,tiddn, &
                      tinum,timas,tifrc,ilga,leva)
      do is=1,isaint
        tiwetrc(:,:,is)=pidryrc(is)
      end do
      call radpari(tinum,timas,tin0,tiphi0,tipsi,piphis0,pidphi0, &
                       tiwetrc,tiddn,rebci,vebci,bcldi, &
                       tifrc,fr1bci,fr2bci,ilga,leva)
    else
      bcldi=0.
      rebci=0.
      vebci=0.
      fr1bci=0.
      fr2bci=0.
    end if
  end if
  !
  !     * meteorological :: variables for pla calculations.
  !
  if (kxtra1 .or. kxtra2) rhoa=pha/(rgas*ta)
  !
  !-----------------------------------------------------------------------
  !       * pm2.5 and pm10
  !
  if (kxtra1) then
    if (isaint > 0 .or. isaext > 0) then
      rhat=0.5
      call sdaprop (pewetrc,pekappa,penuio,pemolw,peddnsl,peddnis,peepsm,piwetrc, &
                        pikappa,pinuio,pimolw,piddnsl,piddnis,piepsm,pimol, &
                        pen0,pephi0,pepsi,peddn,pin0,piphi0,pipsi,pifrcs, &
                        ta,rhat,ilga,leva)
    end if
    radc(1) = 0.5 * 2.5e-06
    radc(2) = 0.5 * 10.e-06
    mr2p5=0.
    mr10=0.
    mr2p5d=0.
    mr10d=0.
    pm2p5=0.
    pm10=0.
    pm2p5d=0.
    pm10d=0.
    if (isaint > 0) then
      call intsdpm(fmmri,fmmrdi,fconci,fconcdi,pinum,pimas,pin0,piphi0,pipsi, &
                       piphis0,pidphi0,pifrc,piddn,piwetrc,pidryrc,radc, &
                       rhoa,ispm,ilga,leva,isaint,kint)
      mr2p5(:,:,1:kint)  = mr2p5(:,:,1:kint)  + fmmri(:,:,1:kint,1)   ! wet PM2.5 MMR
      mr10(:,:,1:kint)   = mr10(:,:,1:kint)   + fmmri(:,:,1:kint,2)   ! wet PM10 MMR
      mr2p5d(:,:,1:kint) = mr2p5d(:,:,1:kint) + fmmrdi(:,:,1:kint,1)  ! dry PM2.5 MMR
      mr10d(:,:,1:kint)  = mr10d(:,:,1:kint)  + fmmrdi(:,:,1:kint,2)  ! dry PM10 MMR
      pm2p5(:,:,1:kint)  = pm2p5(:,:,1:kint)  + fconci(:,:,1:kint,1)  ! wet PM2.5 conc
      pm10(:,:,1:kint)   = pm10(:,:,1:kint)   + fconci(:,:,1:kint,2)  ! wet PM10 conc
      pm2p5d(:,:,1:kint) = pm2p5d(:,:,1:kint) + fconcdi(:,:,1:kint,1) ! dry PM2.5 conc
      pm10d(:,:,1:kint)  = pm10d(:,:,1:kint)  + fconcdi(:,:,1:kint,2) ! dry PM10 conc
    end if
    if (isaext > 0) then
    !
    !     set aerosol species mass fraction for externally mixed aerosol to 1
    !
      pefrc=0.
      do is=1,isaext
        kx=sextf%isaer(is)%ityp
        pefrc(:,:,is,kx)=1.
      end do
      call intsdpm(fmmre,fmmrde,fconce,fconcde,penum,pemas,pen0,pephi0,pepsi, &
                       pephis0,pedphi0,pefrc,peddn,pewetrc,pedryrc,radc, &
                       rhoa,ispm,ilga,leva,isaext,kext)
      mr2p5(:,:,kint+1:kint+kext)  = mr2p5(:,:,kint+1:kint+kext)  + fmmre(:,:,1:kext,1)   ! wet PM2.5 MMR
      mr10(:,:,kint+1:kint+kext)   = mr10(:,:,kint+1:kint+kext)   + fmmre(:,:,1:kext,2)   ! wet PM10 MMR
      mr2p5d(:,:,kint+1:kint+kext) = mr2p5d(:,:,kint+1:kint+kext) + fmmrde(:,:,1:kext,1)  ! dry PM2.5 MMR
      mr10d(:,:,kint+1:kint+kext)  = mr10d(:,:,kint+1:kint+kext)  + fmmrde(:,:,1:kext,2)  ! dry PM10 MMR
      pm2p5(:,:,kint+1:kint+kext)  = pm2p5(:,:,kint+1:kint+kext)  + fconce(:,:,1:kext,1)  ! wet PM2.5 conc
      pm10(:,:,kint+1:kint+kext)   = pm10(:,:,kint+1:kint+kext)   + fconce(:,:,1:kext,2)  ! wet PM10 conc
      pm2p5d(:,:,kint+1:kint+kext) = pm2p5d(:,:,kint+1:kint+kext) + fconcde(:,:,1:kext,1) ! dry PM2.5 conc
      pm10d(:,:,kint+1:kint+kext)  = pm10d(:,:,kint+1:kint+kext)  + fconcde(:,:,1:kext,2) ! dry PM10 conc
    end if
  end if
  !
  !-----------------------------------------------------------------------
  !       * diagnose and filter size distribution.
  !
  if (kxtra2) then
    if (isaint > 0 .or. isaext > 0 .and. isdnum > 1) then

      call sdaprop (pewetrc,pekappa,penuio,pemolw,peddnsl,peddnis,peepsm,piwetrc, &
                        pikappa,pinuio,pimolw,piddnsl,piddnis,piepsm,pimol, &
                        pen0,pephi0,pepsi,peddn,pin0,piphi0,pipsi,pifrcs, &
                        ta,rha,ilga,leva)
      !
      !         * arrays for total aerosol number size distribution and
      !         * aerosol mass for each separate aerosol species. aerosol
      !         * water is also provided. the following indices are used
      !         * for aerosol mass:
      !         * 1 - 1st externally mixed species
      !         * 2 - 2nd externally mixed species
      !         * ...
      !         * kext - last externally mixed species
      !         * kext+1 - aerosol water for externally mixed aerosol
      !         * kext+2 - 1st internally mixed species
      !         * ...
      !         * kext+kint+1 - last internally mixed species
      !         * kext+kint+2 - aerosol water for internally mixed aerosol
      !
      call sdfilt(fnumo,fmaso,pen0,pephi0,pepsi,peddn,pedphi0, &
                      pephis0,pewetrc,penum,pemas,pin0,piphi0,pipsi, &
                      piddn,pidphi0,piphis0,pifrc,piwetrc,pinum, &
                      pimas,ilga,leva)
      !
      !         * convert units so that concentrations will be provided
      !         * instead of mass mixing ratios.
      !
      do kx=1,kext+1
        do is=1,isdnum
          fnumo(:,:,is,kx)=fnumo(:,:,is,kx)*rhoa(:,:)
        end do
      end do
      do kx=1,kext+kint+2
        do is=1,isdnum
          fmaso(:,:,is,kx)=fmaso(:,:,is,kx)*rhoa(:,:)
        end do
      end do
      !
      !         * aerosol number for externally mixed types of aerosol.
      !
      if (kext > 0) then
        tnss=0.
        tnmd=0.
        do kx=1,kext
          cname=aextf%tp(kx)%name
          if (cname(1:7) == 'SEASALT'   ) then
            do isd=1,isdnum
              sssn(:,:,isd)=fnumo(:,:,isd,kx)
              snss(:,isd)=fnumo(:,leva,isd,kx)
              tnss(:)=tnss(:)+fnumo(:,leva,isd,kx)
            end do
          end if
          if (cname(1:7) == 'MINDUST'   ) then
            do isd=1,isdnum
              smdn(:,:,isd)=fnumo(:,:,isd,kx)
              snmd(:,isd)=fnumo(:,leva,isd,kx)
              tnmd(:)=tnmd(:)+fnumo(:,leva,isd,kx)
            end do
          end if
        end do
      end if
      !
      !         * aerosol number for internally mixed types of aerosol.
      !
      if (kint > 0) then
        tnia=0.
        do isd=1,isdnum
          sian(:,:,isd)=fnumo(:,:,isd,kext+1)
          snia(:,isd)=fnumo(:,leva,isd,kext+1)
          tnia(:)=tnia(:)+fnumo(:,leva,isd,kext+1)
        end do
      end if
      !
      !         * aerosol mass for externally mixed types of aerosol.
      !
      sssm=0.
      smss=0.
      tmss=0.
      smdm=0.
      smmd=0.
      tmmd=0.
      ssum=0.
      smsp=0.
      tmsp=0.
      socm=0.
      smoc=0.
      tmoc=0.
      sbcm=0.
      smbc=0.
      tmbc=0.
      if (kext > 0) then
        do kx=1,kext
          cname=aextf%tp(kx)%name
          if (cname(1:7) == 'SEASALT'   ) then
            do isd=1,isdnum
              sssm(:,:,isd)=fmaso(:,:,isd,kx)
              smss(:,isd)=fmaso(:,leva,isd,kx)
              tmss(:)=tmss(:)+fmaso(:,leva,isd,kx)
            end do
          end if
          if (cname(1:7) == 'MINDUST'   ) then
            do isd=1,isdnum
              smdm(:,:,isd)=fmaso(:,:,isd,kx)
              smmd(:,isd)=fmaso(:,leva,isd,kx)
              tmmd(:)=tmmd(:)+fmaso(:,leva,isd,kx)
            end do
          end if
          if (cname(1:8) == 'SULFCOMP' ) then
            do isd=1,isdnum
              ssum(:,:,isd)=fmaso(:,:,isd,kx)
              smsp(:,isd)=fmaso(:,leva,isd,kx)
              tmsp(:)=tmsp(:)+fmaso(:,leva,isd,kx)
            end do
          end if
          if (cname(1:7) == 'ORGCOMP'   ) then
            do isd=1,isdnum
              socm(:,:,isd)=fmaso(:,:,isd,kx)
              smoc(:,isd)=fmaso(:,leva,isd,kx)
              tmoc(:)=tmoc(:)+fmaso(:,leva,isd,kx)
            end do
          end if
          if (cname(1:7) == 'BLKCARB'   ) then
            do isd=1,isdnum
              sbcm(:,:,isd)=fmaso(:,:,isd,kx)
              smbc(:,isd)=fmaso(:,leva,isd,kx)
              tmbc(:)=tmbc(:)+fmaso(:,leva,isd,kx)
            end do
          end if
        end do
      end if
      !
      !         * aerosol mass for internally mixed types of aerosol.
      !
      if (kint > 0) then
        do kx=1,kint
          ikf=kext+kx+1
          cname=aintf%tp(kx)%name
          if (cname(1:7) == 'SEASALT'   ) then
            do isd=1,isdnum
              sssm(:,:,isd)=sssm(:,:,isd)+fmaso(:,:,isd,ikf)
              smss(:,isd)=smss(:,isd)+fmaso(:,leva,isd,ikf)
              tmss(:)=tmss(:)+fmaso(:,leva,isd,ikf)
            end do
          end if
          if (cname(1:7) == 'MINDUST'   ) then
            do isd=1,isdnum
              smdm(:,:,isd)=smdm(:,:,isd)+fmaso(:,:,isd,ikf)
              smmd(:,isd)=smmd(:,isd)+fmaso(:,leva,isd,ikf)
              tmmd(:)=tmmd(:)+fmaso(:,leva,isd,ikf)
            end do
          end if
          if (cname(1:8) == 'SULFCOMP'   ) then
            do isd=1,isdnum
              ssum(:,:,isd)=ssum(:,:,isd)+fmaso(:,:,isd,ikf)
              smsp(:,isd)=smsp(:,isd)+fmaso(:,leva,isd,ikf)
              tmsp(:)=tmsp(:)+fmaso(:,leva,isd,ikf)
            end do
          end if
          if (cname(1:7) == 'ORGCOMP'   ) then
            do isd=1,isdnum
              socm(:,:,isd)=socm(:,:,isd)+fmaso(:,:,isd,ikf)
              smoc(:,isd)=smoc(:,isd)+fmaso(:,leva,isd,ikf)
              tmoc(:)=tmoc(:)+fmaso(:,leva,isd,ikf)
            end do
          end if
          if (cname(1:7) == 'BLKCARB'   ) then
            do isd=1,isdnum
              sbcm(:,:,isd)=sbcm(:,:,isd)+fmaso(:,:,isd,ikf)
              smbc(:,isd)=smbc(:,isd)+fmaso(:,leva,isd,ikf)
              tmbc(:)=tmbc(:)+fmaso(:,leva,isd,ikf)
            end do
          end if
        end do
      end if
      !
      !         * aerosol water content.
      !
      if (kext > 0) then
        do isd=1,isdnum
          sewm(:,:,isd)=fmaso(:,:,isd,kext+1)
          sewh(:,isd)=fmaso(:,leva,isd,kext+1)
        end do
      end if
      if (kint > 0) then
        ikf=kext+kint+2
        do isd=1,isdnum
          siwm(:,:,isd)=fmaso(:,:,isd,ikf)
          siwh(:,isd)=fmaso(:,leva,isd,ikf)
        end do
      end if
      !
      do isd=1,isdnum
        !
        !           * aerosol number and dry mass for all types of aerosol.
        !
        sdnu(:,:,isd)=sum(fnumo(:,:,isd,1:kext),dim=3) &
                         +fnumo(:,:,isd,kext+1)
        sdma(:,:,isd)=sum(fmaso(:,:,isd,1:kext),dim=3) &
                         +sum(fmaso(:,:,isd,kext+2:kext+kint+1),dim=3)
        !
        !           * total dry aerosol mass for externally mixed types.
        !
        do kx=1,kext
          sdco(:,:,isd)=fmaso(:,:,isd,kx)
        end do
        !
        !           * total dry aerosol mass for internally mixed types.
        !
        do kxx=1,kint
          kx=kxx+kext+1
          sdac(:,:,isd)=fmaso(:,:,isd,kx)
        end do
      end do
      !
      !         * vertically integrated volume size distribution.
      !         * aeronet size bins are used.
      !
      rads=0.05e-06
      rade=15.e-06
      drx=0.5*(log10(rade)-log(rads))/(real(isdiag)-1.)
      rads=10.**(log10(rads)-drx)
      rade=10.**(log10(rade)+drx)
      !
      vitrm=dpa/grav
      !
      call vintsd (vvol,pen0,pephi0,pepsi,pedphi0,pephis0, &
                       pewetrc,penum,pemas,pin0,piphi0,pipsi, &
                       pidphi0,piphis0,piwetrc,pinum,pimas,vitrm, &
                       rads,rade,isdiag,ilga,leva)
      !
      !         * save volume size distribution for daytime,
      !         * clear conditions.
      !
      sdvl=0.
      do il=1,ilga
        if (rmua(il) > 0.001 .and. clda(il) < 0.5) then
          sdvl(il,:)=vvol(il,:)
        end if
      end do
      !
    end if
  end if
  !
  return
end subroutine pamd
