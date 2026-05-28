!>    \file
!>    \brief PAM diagnostic calcuations
!!
!!    @authors K. von Salzen
!
!-----------------------------------------------------------------------
module pamdiag_mod

contains

subroutine pamdiag(xrow,ilg,ntrac,iaindt,il1,il2,ilev,klev,leva,ilga, &
                         dp,throw,rhc,ph,cldt,rmu,                &
                         ssldrow,ressrow,vessrow,dsldrow,redsrow, &
                         vedsrow,bcldrow,rebcrow,vebcrow,ocldrow, &
                         reocrow,veocrow,amldrow,reamrow,veamrow, &
                         fr1row,fr2row,sulifrc,rsuifrc,vsuifrc,   &
                         f1sufrc,f2sufrc,bclifrc,rbcifrc,vbcifrc, &
                         f1bcfrc,f2bcfrc,oclifrc,rocifrc,vocifrc, &
                         f1ocfrc,f2ocfrc,sdvlrow,sdnurow,sdmarow, &
                         sdacrow,sdcorow,sssnrow,smdnrow,sianrow, &
                         sssmrow,smdmrow,sewmrow,ssumrow,socmrow, &
                         sbcmrow,siwmrow,tnssrow,tnmdrow,tniarow, &
                         tmssrow,tmmdrow,tmocrow,tmbcrow,tmsprow, &
                         snssrow,snmdrow,sniarow,smssrow,smmdrow, &
                         smocrow,smbcrow,smsprow,siwhrow,sewhrow, &
                         mr25row,mr10row,dr25row,dr10row,         &
                         pm25row,pm10row,dm25row,dm10row,         &
                         xfrcrow,timst,rtstep,radfrc)
  !
  use sdparm, only : ntracs,ntract,kint,kext,isaint
  use compar, only : isdiag,isdnum,kxtra1,kxtra2,pamfq
  !
  implicit none
  !
  !-----------------------------------------------------------------------
  !     * input variables.
  !
  real, intent(in) :: timst !< model time step
  integer, intent(in) :: ilg !< Horizontal (lat/lon) grid cell inde
  integer, intent(in) :: il1 !< Start index of first horizontal grid cell
  integer, intent(in) :: il2 !< Index of last horizontal grid cellx
  integer, intent(in) :: ilev !< Number of vertical grid cells
  integer, intent(in) :: klev  !< Number of vertical levels in the Physics driver\f$[unitless]\f$
  integer, intent(in) :: ntrac !< Number of tracers
  integer, intent(in) :: iaindt !< Index of the first PAM aerosol tracer, in the model's tracers list
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  logical, intent(in) :: radfrc !< Flag for calculation of radiative forcing
  logical, intent(in) :: rtstep !< Flag for radiative transfer model step
  real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Grid-cell mean tracer mass mixing ratio \f$[kg/kg]\$
  real, intent(in), dimension(ilg,ilev) :: throw !< Grid-cell mean temperature of air \f$[K]\f$
  real, intent(in), dimension(ilg,ilev) :: dp !< Depth of grid cells \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev) :: rhc !< Relative humidity for clear sky portion of grid cell
  real, intent(in), dimension(ilg,ilev) :: ph !< Pressure of grid cell centres \f$[Pa]\f$
  real, intent(in), dimension(ilg) :: cldt !< Total cloud fraction
  real, intent(in), dimension(ilg) :: rmu !< Solar zenith angle
  !
  !     * output variables.
  !
  real, intent(out), dimension(ilg,klev) :: ssldrow !< Sea salt aerosol mass loading for each layer
  real, intent(out), dimension(ilg,klev) :: vessrow !< Sea salt effective variance
  real, intent(out), dimension(ilg,klev) :: ressrow !< Sea salt effective radius
  real, intent(out), dimension(ilg,klev) :: dsldrow !< Dust mass loading for each layer
  real, intent(out), dimension(ilg,klev) :: vedsrow !< Dust effective variance
  real, intent(out), dimension(ilg,klev) :: redsrow !< Dust effective radius
  real, intent(out), dimension(ilg,klev) :: bcldrow !< Black carbon mass loading for each layer
  real, intent(out), dimension(ilg,klev) :: vebcrow !< Black carbon effective variance
  real, intent(out), dimension(ilg,klev) :: rebcrow !< Black carbon effective radius
  real, intent(out), dimension(ilg,klev) :: ocldrow !< Organic carbon mass loading for each layer
  real, intent(out), dimension(ilg,klev) :: veocrow !< Organic carbon effective variance
  real, intent(out), dimension(ilg,klev) :: reocrow !< Organic carbon effective radius
  real, intent(out), dimension(ilg,klev) :: amldrow !< Sulfate mass loading for each layer
  real, intent(out), dimension(ilg,klev) :: veamrow !< Sulfate effective variance
  real, intent(out), dimension(ilg,klev) :: reamrow !< Sulfate effective radius
  real, intent(out), dimension(ilg,klev) :: fr1row !< Used for calculations of radiation in the driving model
  real, intent(out), dimension(ilg,klev) :: fr2row !< Used for calculations of radiation in the driving model
  real, intent(out), dimension(ilg,klev) :: sulifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: rsuifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: vsuifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: f1sufrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: f2sufrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: bclifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: rbcifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: vbcifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: f1bcfrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: f2bcfrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: oclifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: rocifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: vocifrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: f1ocfrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,klev) :: f2ocfrc !< Used for diagnosis of radiative forcings
  real, intent(out), dimension(ilg,isdiag) :: sdvlrow !< Aerosol volume size distribution
  real, intent(out), dimension(ilg,isdnum) :: snssrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: snmdrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: sniarow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: smssrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: smmdrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: smocrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: smbcrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: smsprow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: siwhrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,isdnum) :: sewhrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sdnurow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sdmarow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sdacrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sdcorow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sssnrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: smdnrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sianrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sssmrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: smdmrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sewmrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: ssumrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: socmrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: sbcmrow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev,isdnum) :: siwmrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tnssrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tnmdrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tniarow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tmssrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tmmdrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tmocrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tmbcrow !< Extra diagnostic output
  real, intent(out), dimension(ilg) :: tmsprow !< Extra diagnostic output
  real, intent(out), dimension(ilg,ilev) :: mr25row !< Ambient/wet particulate matter mixing ratio for diameter > 2.5 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: mr10row !< Ambient/wet particulate matter mixing ratio for diameter > 10.0 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: dr25row !< Dried particulate matter mixing ratio for diameter > 2.5 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: dr10row !< Dried particulate matter mixing ratio for diameter > 10.0 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: pm25row !< Ambient/wet particulate matter conc. for diameter > 2.5 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: pm10row !< Ambient/wet particulate matter conc. for diameter > 10.0 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: dm25row !< Dried particulate matter conc. for diameter > 2.5 um [kg/m3]
  real, intent(out), dimension(ilg,ilev) :: dm10row !< Dried particulate matter conc. for diameter > 10.0 um [kg/m3]
  real, intent(out), dimension(ilg,ilev,3) :: xfrcrow !<
  !
  !     * diagnostic input variables.
  !
  real, dimension(ilga,leva,ntract) :: trac !< Tracer array
  real, dimension(ilga,leva) :: dpa !< Difference in air pressure between bottom and top of grid cell \f$[Pa]\f$
  real, dimension(ilga,leva) :: ta !< Air temperature \f$[K]\f$
  real, dimension(ilga,leva) :: rha !< Relative humidity \f$[dimensionless]\f$
  real, dimension(ilga,leva) :: pha !< Pressure of grid cell centres \f$[Pa]\f$
  real, dimension(ilga) :: clda !< Cloud fraction
  real, dimension(ilga) :: rmua !< Solar zenith angle
  !
  !     output variables.
  !
  real, dimension(ilga,leva) :: ssld !<
  real, dimension(ilga,leva) :: ress !<
  real, dimension(ilga,leva) :: vess !<
  real, dimension(ilga,leva) :: mdld !<
  real, dimension(ilga,leva) :: remd !<
  real, dimension(ilga,leva) :: vemd !<
  real, dimension(ilga,leva) :: bcld !<
  real, dimension(ilga,leva) :: rebc !<
  real, dimension(ilga,leva) :: vebc !<
  real, dimension(ilga,leva) :: ocld !<
  real, dimension(ilga,leva) :: reoc !<
  real, dimension(ilga,leva) :: veoc !<
  real, dimension(ilga,leva) :: amld !<
  real, dimension(ilga,leva) :: ream !<
  real, dimension(ilga,leva) :: veam !<
  real, dimension(ilga,leva) :: fr1 !<
  real, dimension(ilga,leva) :: fr2 !<
  real, dimension(ilga,leva) :: so4ldi !<
  real, dimension(ilga,leva) :: reso4i !<
  real, dimension(ilga,leva) :: veso4i !<
  real, dimension(ilga,leva) :: fr1so4i !<
  real, dimension(ilga,leva) :: fr2so4i !<
  real, dimension(ilga,leva) :: bcldi !<
  real, dimension(ilga,leva) :: rebci !<
  real, dimension(ilga,leva) :: vebci !<
  real, dimension(ilga,leva) :: fr1bci !<
  real, dimension(ilga,leva) :: fr2bci !<
  real, dimension(ilga,leva) :: ocldi !<
  real, dimension(ilga,leva) :: reoci !<
  real, dimension(ilga,leva) :: veoci !<
  real, dimension(ilga,leva) :: fr1oci !<
  real, dimension(ilga,leva) :: fr2oci !<
  real, dimension(ilga,isdiag) :: sdvl !<
  real, dimension(ilga) :: tnss !<
  real, dimension(ilga) :: tnmd !<
  real, dimension(ilga) :: tnia !<
  real, dimension(ilga) :: tmss !<
  real, dimension(ilga) :: tmmd !<
  real, dimension(ilga) :: tmoc !<
  real, dimension(ilga) :: tmbc !<
  real, dimension(ilga) :: tmsp !<
  real, dimension(ilga,isdnum) :: snss !<
  real, dimension(ilga,isdnum) :: snmd !<
  real, dimension(ilga,isdnum) :: snia !<
  real, dimension(ilga,isdnum) :: smss !<
  real, dimension(ilga,isdnum) :: smmd !<
  real, dimension(ilga,isdnum) :: smoc !<
  real, dimension(ilga,isdnum) :: smbc !<
  real, dimension(ilga,isdnum) :: smsp !<
  real, dimension(ilga,isdnum) :: siwh !<
  real, dimension(ilga,isdnum) :: sewh !<
  real, dimension(ilga,leva,isdnum) :: sdnu !<
  real, dimension(ilga,leva,isdnum) :: sdma !<
  real, dimension(ilga,leva,isdnum) :: sdac !<
  real, dimension(ilga,leva,isdnum) :: sdco !<
  real, dimension(ilga,leva,isdnum) :: sssn !<
  real, dimension(ilga,leva,isdnum) :: smdn !<
  real, dimension(ilga,leva,isdnum) :: sian !<
  real, dimension(ilga,leva,isdnum) :: sssm !<
  real, dimension(ilga,leva,isdnum) :: smdm !<
  real, dimension(ilga,leva,isdnum) :: sewm !<
  real, dimension(ilga,leva,isdnum) :: ssum !<
  real, dimension(ilga,leva,isdnum) :: socm !<
  real, dimension(ilga,leva,isdnum) :: sbcm !<
  real, dimension(ilga,leva,isdnum) :: siwm !<
  real, dimension(ilga,leva,kext+kint) :: mr2p5  !< wet PM2.5 MMR separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: mr10   !< wet PM10 MMR separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: mr2p5d !< dry PM2.5 MMR separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: mr10d  !< dry PM10 MMR separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: pm2p5  !< wet PM2.5 conc separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: pm10   !< wet PM10 conc separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: pm2p5d !< dry PM2.5 conc separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,kext+kint) :: pm10d  !< dry PM10 conc separated by aerosol type (int and ext mixed)
  real, dimension(ilga,leva,isaint) :: xifrc !<
  !
  !     internal work variables
  !
  real :: dtpam
  integer :: msgp1a !<
  integer :: n !<
  integer :: ns !<
  !
  !-----------------------------------------------------------------------
  !     * calculations for full vertical domain.
  !
  if (leva > ilev) call xit('PAMDIAG',-1)
  !
  !     copy aerosol tracer fields.
  !
  msgp1a=ilev  -leva+1
  do ns=1,ntracs
    n=iaindt + ns - 1
    trac (1:ilga,1:leva,ns)=xrow(il1:il2,msgp1a:ilev,n)
  end do
  !
  !     temperature and relative humidity.
  !
  ta  =throw(il1:il2,msgp1a:ilev)
  rha =rhc  (il1:il2,msgp1a:ilev)
  dpa =dp   (il1:il2,msgp1a:ilev)
  pha =ph   (il1:il2,msgp1a:ilev)
  clda=cldt (il1:il2)
  rmua=rmu  (il1:il2)
  !
  !     diagnosis of radiation and other parameters based
  !     on size distributions predicted by pam.
  !
  dtpam=timst * real(pamfq)
  call pamd(trac,ta,rha,pha,ssld,ress,vess,mdld,remd,vemd,    &
                bcld,rebc,vebc,ocld,reoc,veoc,amld,ream,veam, &
                fr1,fr2,so4ldi,reso4i,veso4i,fr1so4i,fr2so4i, &
                bcldi,rebci,vebci,fr1bci,fr2bci,ocldi,reoci,  &
                veoci,fr1oci,fr2oci,xifrc,mr2p5,mr10,         &
                mr2p5d,mr10d,pm2p5,pm10,pm2p5d,pm10d,         &
                dpa,clda,rmua,tnss,tnmd,tnia,tmss,tmmd,tmoc,  &
                tmbc,tmsp,snss,snmd,snia,smss,smmd,smoc,smbc, &
                smsp,siwh,sewh,sdnu,sdma,sdac,sdco,sssn,smdn, &
                sian,sssm,smdm,sewm,ssum,socm,sbcm,siwm,sdvl, &
                dtpam,leva,ilga,rtstep,radfrc)
  !
  !     results that are used for calculations of radiation
  !     in the driving model.
  !
  if (rtstep) then
    ssldrow(il1:il2,msgp1a:ilev)=ssld
    ressrow(il1:il2,msgp1a:ilev)=ress*1.e+06
    vessrow(il1:il2,msgp1a:ilev)=vess
    dsldrow(il1:il2,msgp1a:ilev)=mdld
    redsrow(il1:il2,msgp1a:ilev)=remd*1.e+06
    vedsrow(il1:il2,msgp1a:ilev)=vemd
    bcldrow(il1:il2,msgp1a:ilev)=bcld
    rebcrow(il1:il2,msgp1a:ilev)=rebc*1.e+06
    vebcrow(il1:il2,msgp1a:ilev)=vebc
    ocldrow(il1:il2,msgp1a:ilev)=ocld
    reocrow(il1:il2,msgp1a:ilev)=reoc*1.e+06
    veocrow(il1:il2,msgp1a:ilev)=veoc
    amldrow(il1:il2,msgp1a:ilev)=amld
    reamrow(il1:il2,msgp1a:ilev)=ream*1.e+06
    veamrow(il1:il2,msgp1a:ilev)=veam
    fr1row (il1:il2,msgp1a:ilev)=fr1
    fr2row (il1:il2,msgp1a:ilev)=fr2
  end if
  !
  !     results that are used for diagnosis of radiative forcings.
  !
  if (radfrc) then
    sulifrc(il1:il2,msgp1a:ilev)=so4ldi
    rsuifrc(il1:il2,msgp1a:ilev)=reso4i*1.e+06
    vsuifrc(il1:il2,msgp1a:ilev)=veso4i
    f1sufrc(il1:il2,msgp1a:ilev)=fr1so4i
    f2sufrc(il1:il2,msgp1a:ilev)=fr2so4i
    bclifrc(il1:il2,msgp1a:ilev)=bcldi
    rbcifrc(il1:il2,msgp1a:ilev)=rebci*1.e+06
    vbcifrc(il1:il2,msgp1a:ilev)=vebci
    f1bcfrc(il1:il2,msgp1a:ilev)=fr1bci
    f2bcfrc(il1:il2,msgp1a:ilev)=fr2bci
    oclifrc(il1:il2,msgp1a:ilev)=ocldi
    rocifrc(il1:il2,msgp1a:ilev)=reoci*1.e+06
    vocifrc(il1:il2,msgp1a:ilev)=veoci
    f1ocfrc(il1:il2,msgp1a:ilev)=fr1oci
    f2ocfrc(il1:il2,msgp1a:ilev)=fr2oci
  end if
  !
  !     extra diagnostic output.
  !
  if (kxtra1) then
    ! wet PM mixing ratios
    mr25row(il1:il2,msgp1a:ilev)=sum(mr2p5, dim=3)
    mr10row(il1:il2,msgp1a:ilev)=sum(mr10, dim=3)
    ! dry PM mixing ratios
    dr25row(il1:il2,msgp1a:ilev)=sum(mr2p5d, dim=3)
    dr10row(il1:il2,msgp1a:ilev)=sum(mr10d, dim=3)
    ! wet PM mass concentrations
    pm25row(il1:il2,msgp1a:ilev)=sum(pm2p5, dim=3)
    pm10row(il1:il2,msgp1a:ilev)=sum(pm10, dim=3)
    ! dry PM mass concentrations
    dm25row(il1:il2,msgp1a:ilev)=sum(pm2p5d, dim=3)
    dm10row(il1:il2,msgp1a:ilev)=sum(pm10d, dim=3)
    
    if (isaint >= 3) then
       xfrcrow(il1:il2,msgp1a:ilev,:)=xifrc(:,:,:)
    end if
  end if
  if (kxtra2) then
    sdvlrow(il1:il2,:)=sdvl(:,:)
    if (isdnum > 1) then
      snssrow(il1:il2,:)=snss
      snmdrow(il1:il2,:)=snmd
      sniarow(il1:il2,:)=snia
      smssrow(il1:il2,:)=smss
      smmdrow(il1:il2,:)=smmd
      smocrow(il1:il2,:)=smoc
      smbcrow(il1:il2,:)=smbc
      smsprow(il1:il2,:)=smsp
      siwhrow(il1:il2,:)=siwh
      sewhrow(il1:il2,:)=sewh
      sdnurow(il1:il2,msgp1a:ilev,:)=sdnu
      sdmarow(il1:il2,msgp1a:ilev,:)=sdma
      sdacrow(il1:il2,msgp1a:ilev,:)=sdac
      sdcorow(il1:il2,msgp1a:ilev,:)=sdco
      sssnrow(il1:il2,msgp1a:ilev,:)=sssn
      smdnrow(il1:il2,msgp1a:ilev,:)=smdn
      sianrow(il1:il2,msgp1a:ilev,:)=sian
      sssmrow(il1:il2,msgp1a:ilev,:)=sssm
      smdmrow(il1:il2,msgp1a:ilev,:)=smdm
      sewmrow(il1:il2,msgp1a:ilev,:)=sewm
      ssumrow(il1:il2,msgp1a:ilev,:)=ssum
      socmrow(il1:il2,msgp1a:ilev,:)=socm
      sbcmrow(il1:il2,msgp1a:ilev,:)=sbcm
      siwmrow(il1:il2,msgp1a:ilev,:)=siwm
      tnssrow(il1:il2)=tnss
      tnmdrow(il1:il2)=tnmd
      tniarow(il1:il2)=tnia
      tmssrow(il1:il2)=tmss
      tmmdrow(il1:il2)=tmmd
      tmocrow(il1:il2)=tmoc
      tmbcrow(il1:il2)=tmbc
      tmsprow(il1:il2)=tmsp
    end if
  end if
  !
  !     the same fields as in the previous section but for the
  !     region that is outside of the pam domain.
  !
  if (leva < ilev) then
    if (rtstep) then
      ssldrow(il1:il2,1:msgp1a-1)=0.
      ressrow(il1:il2,1:msgp1a-1)=0.
      vessrow(il1:il2,1:msgp1a-1)=0.
      dsldrow(il1:il2,1:msgp1a-1)=0.
      redsrow(il1:il2,1:msgp1a-1)=0.
      vedsrow(il1:il2,1:msgp1a-1)=0.
      bcldrow(il1:il2,1:msgp1a-1)=0.
      rebcrow(il1:il2,1:msgp1a-1)=0.
      vebcrow(il1:il2,1:msgp1a-1)=0.
      ocldrow(il1:il2,1:msgp1a-1)=0.
      reocrow(il1:il2,1:msgp1a-1)=0.
      veocrow(il1:il2,1:msgp1a-1)=0.
      amldrow(il1:il2,1:msgp1a-1)=0.
      reamrow(il1:il2,1:msgp1a-1)=0.
      veamrow(il1:il2,1:msgp1a-1)=0.
      fr1row (il1:il2,1:msgp1a-1)=0.
      fr2row (il1:il2,1:msgp1a-1)=0.
    end if
    if (radfrc) then
      sulifrc(il1:il2,1:msgp1a-1)=0.
      rsuifrc(il1:il2,1:msgp1a-1)=0.
      vsuifrc(il1:il2,1:msgp1a-1)=0.
      f1sufrc(il1:il2,1:msgp1a-1)=0.
      f2sufrc(il1:il2,1:msgp1a-1)=0.
      bclifrc(il1:il2,1:msgp1a-1)=0.
      rbcifrc(il1:il2,1:msgp1a-1)=0.
      vbcifrc(il1:il2,1:msgp1a-1)=0.
      f1bcfrc(il1:il2,1:msgp1a-1)=0.
      f2bcfrc(il1:il2,1:msgp1a-1)=0.
      oclifrc(il1:il2,1:msgp1a-1)=0.
      rocifrc(il1:il2,1:msgp1a-1)=0.
      vocifrc(il1:il2,1:msgp1a-1)=0.
      f1ocfrc(il1:il2,1:msgp1a-1)=0.
      f2ocfrc(il1:il2,1:msgp1a-1)=0.
    end if
    if (kxtra2) then
       sdnurow(il1:il2,1:msgp1a-1,:)=0.
       sdmarow(il1:il2,1:msgp1a-1,:)=0.
       sdacrow(il1:il2,1:msgp1a-1,:)=0.
       sdcorow(il1:il2,1:msgp1a-1,:)=0.
       sssnrow(il1:il2,1:msgp1a-1,:)=0.
       smdnrow(il1:il2,1:msgp1a-1,:)=0.
       sianrow(il1:il2,1:msgp1a-1,:)=0.
       sssmrow(il1:il2,1:msgp1a-1,:)=0.
       smdmrow(il1:il2,1:msgp1a-1,:)=0.
       sewmrow(il1:il2,1:msgp1a-1,:)=0.
       ssumrow(il1:il2,1:msgp1a-1,:)=0.
       socmrow(il1:il2,1:msgp1a-1,:)=0.
       sbcmrow(il1:il2,1:msgp1a-1,:)=0.
       siwmrow(il1:il2,1:msgp1a-1,:)=0.
    end if
    if (kxtra1) then
       mr25row(il1:il2,1:msgp1a-1)=0.
       mr10row(il1:il2,1:msgp1a-1)=0.
       dr25row(il1:il2,1:msgp1a-1)=0.
       dr10row(il1:il2,1:msgp1a-1)=0.
       pm25row(il1:il2,1:msgp1a-1)=0.
       pm10row(il1:il2,1:msgp1a-1)=0.
       dm25row(il1:il2,1:msgp1a-1)=0.
       dm10row(il1:il2,1:msgp1a-1)=0.
    
       if (isaint >= 3) then
          xfrcrow(il1:il2,1:msgp1a-1,:)=0.0
       end if
    end if
  end if
  !

  return
  !
end subroutine pamdiag

end module pamdiag_mod
