!> \brief Calculation of wet particle radius and hygroscopic aerosol
!>       properties for humidity growth.
!>       Make sure that dry aerosol density is up-to-date before
!>       the call of this subroutine.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine sdaprop (pewetrc,pekappa,penuio,pemolw,peddnsl,peddnis,peepsm,piwetrc, &
                          pikappa,pinuio,pimolw,piddnsl,piddnis,piepsm,amnitmol, &
                          pen0,pephi0,pepsi,peddn,pin0,piphi0,pipsi,pifrcs, &
                          ta,rha,ilga,leva)
  !
  use sdparm, only : aextf,aextfg,aintfg,isaext,isaint, &
                         kext,kexts,kint,kints,kintno3, &
                         pedryrc,pidryrc,pislti,pisltx,pesltx,dnh2o,wslt, &
                         r0,sextf,sintf,ylarges,yna,ypi,ytiny,ysmall,nsltcmpd, &
                         densslt,sltnuio,ina, &
                         nsltcmpd,npnt,pkatpi,rhpnt
  use sdphys, only : rgasm,rhoh2o,wh2o
  use fpdef,  only : r8
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(out), dimension(ilga,leva,isaext) :: pewetrc !< Total/wet paricle radius \f$[m]\f$, external mixture
  real, intent(out), dimension(ilga,leva,isaint) :: piwetrc !< Total/wet paricle radius \f$[m]\f$, internal mixture
  real, intent(out), dimension(ilga,leva,isaint) :: amnitmol !< Ammonium nitrate molality \f$[mol/kg^3]\f$, internal mixture
  real, intent(out), dimension(ilga,leva,isaext) :: pekappa !<
  real, intent(out), dimension(ilga,leva,isaint) :: pikappa !<
  real, intent(out), dimension(ilga,leva,isaext) :: penuio !<
  real, intent(out), dimension(ilga,leva,isaint) :: pinuio !<
  real, intent(out), dimension(ilga,leva,isaext) :: pemolw !<
  real, intent(out), dimension(ilga,leva,isaint) :: pimolw !<
  real, intent(out), dimension(ilga,leva,isaext) :: peepsm !<
  real, intent(out), dimension(ilga,leva,isaint) :: piepsm !<
  real, intent(out), dimension(ilga,leva,isaext) :: peddnsl !< Density of soluble dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(out), dimension(ilga,leva,isaint) :: piddnsl !< Density of soluble dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, intent(out), dimension(ilga,leva,isaext) :: peddnis !< Density of insoluble dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(out), dimension(ilga,leva,isaint) :: piddnis !< Density of insoluble dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, intent(in), dimension(ilga,leva) :: rha !< Relative humidity for clear sky portion of grid cell
  real, intent(in), dimension(ilga,leva) :: ta !< Air temperature \f$[K]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
  real, intent(in), dimension(ilga,leva,isaint,kints) :: pifrcs !< Salt mass fraction
  !
  integer :: il !<
  integer :: it !<
  integer :: is !<
  integer :: isi !<
  integer :: itx !<
  integer :: itox !<
  integer :: l !<
  integer :: kx !<
  integer :: kxt !<
  integer :: ntx !<
  real :: aphi !<
  real :: ddry !<
  real :: vdry !<
  real, parameter :: yotrd = 1./3. !<
  integer, parameter :: itmax=3 ! number of iterations
  !
  integer, dimension(ilga,leva) :: ito !<
  real, dimension(ilga,leva) :: rhat !<
  real, dimension(ilga,leva) :: sfctw !<
  real, dimension(ilga,leva) :: ak !<
  real, dimension(ilga,leva) :: wgt !<
  real, dimension(ilga,leva) :: fgrwth !<
  real, dimension(ilga,leva) :: vnok !<
  real, dimension(ilga,leva) :: term !<
  real, dimension(ilga,leva) :: term1 !<
  real, dimension(ilga,leva) :: term2 !<
  real, dimension(ilga,leva) :: akelvl !<
  real, dimension(ilga,leva) :: akelvh !<
  real, dimension(ilga,leva) :: akelv !<
  real, dimension(ilga,leva) :: vfrc !<
  real, dimension(ilga,leva) :: vtot !<
  real, dimension(ilga,leva) :: avgvt !<
  real, dimension(ilga,leva) :: avggf !<
  real, dimension(ilga,leva) :: volsd !<
  real, dimension(ilga,leva) :: volsdt !<
  real, dimension(ilga,leva,nsltcmpd) :: pkatpi1 !<
  real, dimension(ilga,leva,nsltcmpd) :: pkatpi2 !<
  real, dimension(ilga,leva,isaint) :: pikap !<
  real, dimension(ilga,leva,isaext) :: pekap !<
  real, dimension(isaint) :: pikmax !<
  real, dimension(isaext) :: pekmax !<
  real, dimension(ilga,leva,isaint,kints) :: pivfrc !<
  real, dimension(ilga,leva,isaint,kints) :: pivfrcsl !<
  real, dimension(ilga,leva,isaint,kints) :: pivfrcisl !<
  real, dimension(ilga,leva,isaint) :: pivfrct !<
  real, dimension(ilga,leva,isaint) :: pivfrcslt !<
  real, dimension(ilga,leva,isaint) :: pivfrcislt !<
  real, dimension(ilga,leva,isaint) :: pifrcslt !<
  real, dimension(ilga,leva,isaint) :: pifrcislt !<
  real(r8), dimension(ilga,leva) :: dbl1 !<
  real(r8), dimension(ilga,leva) :: dbl2 !<
  real(r8), dimension(ilga,leva) :: dbl3 !<
  !
  !-----------------------------------------------------------------------
  !     * restrict relative humidity to valid range.
  !
  rhat=max(0.1,min(0.99,rha))
  !
  !     * surface tension of water.
  !
  sfctw=0.0761-1.55e-04*(ta-273.)
  !
  !     * a-term in koehler equation (for curvature effect).
  !
  ak=4.*wh2o*sfctw/(rgasm*ta*rhoh2o)
  ak=ak*(ypi/6.)**yotrd
  !
  !-----------------------------------------------------------------------
  !     * hygroscopicity (kappa parameter) of individual salts.
  !
  !     * parameters for humidity interpolation.
  !
  ito=2
  do it=1,npnt-1
    do l=1,leva
      do il=1,ilga
        if (rhat(il,l) > rhpnt(it) ) ito(il,l)=it+1
      end do
    end do
  end do
  do l=1,leva
    do il=1,ilga
      itox=ito(il,l)
      wgt(il,l)=(rhpnt(itox)-rhat(il,l))/(rhpnt(itox)-rhpnt(itox-1))
    end do
  end do
  do l=1,leva
    do il=1,ilga
      itox=ito(il,l)
      pkatpi1(il,l,:)=pkatpi(itox-1,:)
      pkatpi2(il,l,:)=pkatpi(itox,:)
    end do
  end do 
  !
  !     * hygroscopicity of the externally mixed aerosol species.
  !
  if (kext > 0) then
    do is=1,isaext
      kx=sextf%isaer(is)%ityp
      ntx = pesltx(kx)
      if ( ntx .ne. ina) then
        if ( abs(aextf%tp(kx)%kappa-yna) > ytiny ) then
          pekap(:,:,is)=aextf%tp(kx)%kappa
          pekappa(:,:,is)=aextf%tp(kx)%kappa
        else
          pekap(:,:,is)=wgt*pkatpi1(:,:,ntx)+(1.-wgt)*pkatpi2(:,:,ntx)
          pekappa(:,:,is)=pkatpi(npnt,ntx)
        endif
        pekmax(is)=maxval(pekap(:,:,is))
        if ( abs(aextf%tp(kx)%nuio-yna) > ytiny ) then
          penuio(:,:,is)=aextf%tp(kx)%nuio-yna
        else
          penuio(:,:,is)=sltnuio(ntx)
        endif
        pemolw(:,:,is)=wslt(ntx)
        if (pkatpi(npnt,ntx) > ytiny) then
          peddnsl=peddn
          peddnis=0.
          peepsm=1.
        else
          peddnis=peddn
          peddnsl=0.
          peepsm=0.
        end if
      end if        
    end do
  end if
  if (kint > 0) then
    !
    !       * volume fractions of internally mixed species, derived from mass fractions.
    !
    pivfrc=0.
    pivfrcsl=0.
    pivfrcisl=0.
    pivfrct=0.
    pivfrcslt=0.
    pivfrcislt=0.
    pifrcslt=0.
    pifrcislt=0.
    do is=1,isaint
      do kx=1,kints
        ntx=pislti(kx)
        isi=sintf%isaer(is)%isi
        pivfrc(:,:,is,kx)= pifrcs(:,:,isi,kx)/densslt(pislti(kx))
        pivfrct(:,:,is)=pivfrct(:,:,is)+pivfrc(:,:,is,kx)
        if (pkatpi(npnt,ntx) > ytiny) then
          pivfrcsl(:,:,is,kx)=pivfrc(:,:,is,kx)
          pivfrcslt(:,:,is)=pivfrcslt(:,:,is)+pivfrcsl(:,:,is,kx)
          pifrcslt(:,:,is)=pifrcslt(:,:,is)+pifrcs(:,:,isi,kx)
        else
          pivfrcisl(:,:,is,kx)=pivfrc(:,:,is,kx)
          pivfrcislt(:,:,is)=pivfrcislt(:,:,is)+pivfrcisl(:,:,is,kx)
          pifrcislt(:,:,is)=pifrcislt(:,:,is)+pifrcs(:,:,isi,kx)
        end if
      end do
    end do
    !
    !       * apply ZSR-rule to obtain volume-weighted mean hygroscopicity.
    !
    pikap=0.
    pikappa=0.
    pinuio=0.
    pimolw=0.
    piepsm=0.
    do is=1,isaint
      do kx=1,kints
        ntx=pislti(kx)
        where (pivfrc(:,:,is,kx)>ytiny)
          pikap(:,:,is)=pikap(:,:,is)+pivfrc(:,:,is,kx) &
                       *(wgt*pkatpi1(:,:,ntx)+(1.-wgt)*pkatpi2(:,:,ntx))
        end where
        where (pivfrcsl(:,:,is,kx)>ytiny)
          pikappa(:,:,is)=pikappa(:,:,is)+pivfrcsl(:,:,is,kx)*pkatpi(npnt,ntx)
          pinuio(:,:,is)=pinuio(:,:,is)+pivfrcsl(:,:,is,kx)*sltnuio(ntx)
          pimolw(:,:,is)=pimolw(:,:,is)+pivfrcsl(:,:,is,kx)*wslt(ntx)
        end where
      end do
      where (pivfrct(:,:,is)>ytiny)
        pikap(:,:,is)=pikap(:,:,is)/pivfrct(:,:,is)
      end where
      where (pivfrcslt(:,:,is)>ytiny)
        pikappa(:,:,is)=pikappa(:,:,is)/pivfrcslt(:,:,is)
        pinuio(:,:,is)=pinuio(:,:,is)/pivfrcslt(:,:,is)
        pimolw(:,:,is)=pimolw(:,:,is)/pivfrcslt(:,:,is)
        piddnsl(:,:,is)=pifrcslt(:,:,is)/pivfrcslt(:,:,is)
        piepsm(:,:,is)=pifrcslt(:,:,is)/(pifrcslt(:,:,is)+pifrcislt(:,:,is))
      end where
      where (pivfrcislt(:,:,is)>ytiny)
        piddnis(:,:,is)=pifrcislt(:,:,is)/pivfrcislt(:,:,is)
      else where (pivfrcslt(:,:,is)<=ytiny)
        pikap(:,:,is)=yna
        pikappa(:,:,is)=yna
        pinuio(:,:,is)=yna
        pimolw(:,:,is)=yna
        piddnsl(:,:,is)=yna
        piddnis(:,:,is)=yna
        piepsm(:,:,is)=yna
      end where
    end do
    do is=1,isaint
      pikmax(is)=maxval(pikap(:,:,is))
    end do
  end if
  !
  !     * wet particle size for ensemble of test particles.
  !
  if (kext > 0) then
    do is=1,isaext
      if (pekmax(is) > ytiny) then
        volsdt=0.
        avgvt=0.
        do it=1,aextfg%sec(is)%ntstp
          ddry=2.*aextfg%sec(is)%radt(it)
          !
          !      * volume of dry test particle.
          !
          vdry=(ypi/6.)*ddry**3
          !
          !      * volume of particle in absence of Kelvin effect.
          !
          fgrwth=1.+pekap(:,:,is)*rhat/(1.-rhat)
          vnok=vdry*fgrwth
          !
          !      * bracket solution for Kelvin term.
          !
          term=ak*vdry**(-yotrd)
          term1=exp(term)
          akelvh=term1
          term2=-yotrd
          term=vnok
          term1=term**term2
          term=ak*term1
          term1=exp(term)
          akelvl=term1
          !
          !      * initial guess for Kelvin term and volume fraction
          !      * of water (relative to dry particle).
          !
          akelv=.5*(akelvh+akelvl)
          vfrc=pekap(:,:,is)*(rhat/akelv)/(1.-rhat/akelv)
          !
          !      * iterative calculation of volume fraction of water
          !      * and total particle volume for each test particle.
          !
          do itx=1,itmax
            fgrwth=1.+vfrc
            vtot=vdry*fgrwth
            term2=-yotrd
            term=vtot
            term1=term**term2
            term=ak*term1
            term1=exp(term)
            akelv=term1
            vfrc=pekap(:,:,is)*(rhat/akelv)/(1.-rhat/akelv)
          end do
          fgrwth=1.+vfrc
          vtot=vdry*fgrwth
          !
          !      * volume size distribution and total volume
          !      * for test particles.
          !
          aphi=log(.5*ddry/r0)
          term=0.
          where (abs(pepsi(:,:,is)-yna) > ytiny)
            term=-pepsi(:,:,is)*(aphi-pephi0(:,:,is))**2
          end where
          term1=exp(term)
          where (abs(pepsi(:,:,is)-yna) > ytiny)
            volsd=vdry*pen0(:,:,is)*term1
            volsdt=volsdt+volsd
            avgvt=avgvt+vfrc*volsd
          end where
        end do
        !
        !        * volume-weighted volume fraction of water for each section.
        !
        where (2+abs(exponent(avgvt) - exponent(volsdt)) &
            < maxexponent(avgvt) .and. volsdt/=0. )
          avgvt=avgvt/volsdt
        end where
        !
        !        * average aerosol radius growth factor and wet particle radius.
        !
        fgrwth=1.+avgvt
        term2=yotrd
        term=fgrwth
        dbl1=term2
        dbl2=term
        dbl3=dbl2**dbl1
        avggf=dbl3
        pewetrc(:,:,is)=pedryrc(is)*avggf
      else
        pewetrc(:,:,is)=pedryrc(is)
      end if
    end do
  end if
  if (kint > 0) then
    do is=1,isaint
      if (pikmax(is) > ytiny) then
        volsdt=0.
        avgvt=0.
        do it=1,aintfg%sec(is)%ntstp
          ddry=2.*aintfg%sec(is)%radt(it)
          !  
          !      * volume of dry test particle.
          !
          vdry=(ypi/6.)*ddry**3
          !
          !      * volume of particle in absence of Kelvin effect.
          !
          fgrwth=1.
          where (abs(piepsm(:,:,is)-yna) > ysmall)
            fgrwth=fgrwth+pikap(:,:,is)*rhat/(1.-rhat)
          end where
          vnok=vdry*fgrwth
          !
          !      * bracket solution for Kelvin term.
          !
          term=ak*vdry**(-yotrd)
          term1=exp(term)
          akelvh=term1
          term2=-yotrd
          term=vnok
          term1=term**term2
          term=ak*term1
          term1=exp(term)
          akelvl=term1
          !
          !      * initial guess for kelvin term and volume fraction
          !      * of water (relative to dry particle).
          !
          akelv=.5*(akelvh+akelvl)
          where (abs(piepsm(:,:,is)-yna) > ysmall)
            vfrc=pikap(:,:,is)*(rhat/akelv)/(1.-rhat/akelv)
          else where
            vfrc=0.
          end where
          !
          !      * iterative calculation of volume fraction of water
          !      * and total particle volume for each test particle.
          !
          do itx=1,itmax
            fgrwth=1.+vfrc
            vtot=vdry*fgrwth
            term2=-yotrd
            term=vtot
            term1=term**term2
            term=ak*term1
            term1=exp(term)
            akelv=term1
            where (abs(piepsm(:,:,is)-yna) > ysmall)
              vfrc=pikap(:,:,is)*(rhat/akelv)/(1.-rhat/akelv)
            else where
              vfrc=0.
            end where
          end do
          fgrwth=1.+vfrc
          vtot=vdry*fgrwth
          !
          !      * volume size distribution and total volume
          !      * for test particles.
          !
          aphi=log(.5*ddry/r0)
          term=0.
          where (abs(pipsi(:,:,is)-yna) > ytiny &
              .and. pipsi(:,:,is) < ylarges)
            term=-pipsi(:,:,is)*(aphi-piphi0(:,:,is))**2
          end where
          term1=exp(term)
          where (abs(pipsi(:,:,is)-yna) > ytiny)
            volsd=vdry*pin0(:,:,is)*term1
            volsdt=volsdt+volsd
            avgvt=avgvt+vfrc*volsd
          end where
        end do
        !
        !        * volume-weighted volume fraction of water for each section.
        !
        where (2+abs(exponent(avgvt) - exponent(volsdt)) &
              < maxexponent(avgvt) .and. volsdt/=0. )
          avgvt=avgvt/volsdt
        end where
        !
        !        * average aerosol radius growth factor and wet particle radius.
        !
        fgrwth=1.+avgvt
        term2=yotrd
        term=fgrwth
        dbl1=term2
        dbl2=term
        dbl3=dbl2**dbl1
        avggf=dbl3
        piwetrc(:,:,is)=pidryrc(is)*avggf
      else
        piwetrc(:,:,is)=pidryrc(is)
        akelv=1.
      end if
      !
      !     * equilibrium ammonium nitrate molality (mol/kg-H2O).
      !
      amnitmol(:,:,is)=1.
      if ( kintno3 > 0 ) then
        ntx=pisltx(kintno3)
        where (abs(piepsm(:,:,is)-yna) > ysmall)
          amnitmol(:,:,is)=(akelv/rhat-1.)/((wgt*pkatpi1(:,:,ntx)+(1.-wgt)*pkatpi2(:,:,ntx)) &
                        *wslt(ntx)*dnh2o/densslt(ntx))
        end where
      endif 
    end do
  end if
  !
  return
end subroutine sdaprop

!> \file
