!> \file
!> \brief Diagnostic aerosol parameters internal to PAM.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine pamdi(cnt,cn20,cn50,cn100,cn200,cntw,cn20w,cn50w, &
                       cn100w,cn200w,cc02,cc04,cc08,cc16,acas,acoa, &
                       acbc,acno3,acnh4,acss,acmd,acslt, &
                       sups,ccn,ccne,rcri,vccn,vcne, &
                       pemas,penum,pen0,pephi0,pepsi,pephis0, &
                       pedphi0,pecdnc,peddn,pimas,pinum,pin0, &
                       piphi0,pipsi,piphis0,pidphi0,picdnc,piddn, &
                       pifrc,pifrcs,pirci,ta,rhoa,szclf, &
                       szmlwc,svf,vitrm,zcthr,svref,ilga,leva)
  !
  use sdparm, only : iexkap,iinkap,isaext,isaint,isaintb, &
                         kext,kint,kints, &
                         pedryrb,pedryrc,pidryr,pidryrb,pidryrc, &
                         sextf,ysmall
  use scparm, only : isextb,isintb
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in) :: zcthr !<
  real, intent(in) :: svref !<
  real, intent(out), dimension(ilga) :: vccn !< Vertically integrated instantaneous cloud droplet number concentration \f$[/m^2]\f$
  real, intent(out), dimension(ilga) :: vcne !< Vertically integrated instantaneous cloud droplet number concentration, empirical approach \f$[/m^2]\f$
  real, intent(out), dimension(ilga,leva)   :: cnt !< Total aerosol number concentration \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn20 !< Aerosol number concentration, particle diameter > 20nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn50 !< Aerosol number concentration, particle diameter > 50nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn100 !< Aerosol number concentration, particle diameter > 100nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn200 !< Aerosol number concentration, particle diameter > 200nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cntw !< Wet aerosol number concentration \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn20w !< Wet aerosol number concentration, particle diameter > 20nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn50w !< Wet aerosol number concentration, particle diameter > 50nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn100w !< Wet aerosol number concentration, particle diameter > 100nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva)   :: cn200w !< Wet aerosol number concentration, particle diameter > 200nm \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva) :: acas !< Ammonium sulphate mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: acoa !< Organic aerosol mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: acbc !< Black carbon mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: acno3 !< Nitrate mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: acnh4 !< Ammonium mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: acss !< Sea salt mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: acmd !< Mineral dust mass concentration \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva) :: sups !< Maximum water vapour supersaturation in cloud \f$[%]\f$
  real, intent(out), dimension(ilga,leva) :: ccn !< Instantaneous cloud droplet number concentration \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva) :: rcri !< Critical aerosol radius for cloud activation \f$[m]\f$
  real, intent(out), dimension(ilga,leva) :: cc02 !< Cloud condensation nuclei concentration at 0.2% supersaturation \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva) :: cc04 !< Cloud condensation nuclei concentration at 0.4% supersaturation \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva) :: cc08 !< Cloud condensation nuclei concentration at 0.8% supersaturation \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva) :: cc16 !< Cloud condensation nuclei concentration at 1.6% supersaturation \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva) :: ccne !< Cloud droplet number concentration, empirical approach \f$[/cm^3]\f$
  real, intent(out), dimension(ilga,leva,kints) :: acslt !< Salt mass concentration \f$[kg/m^3]\f$
  !
  real, intent(in), dimension(ilga,leva) :: ta !< Air temperature \f$[K]\f$
  real, intent(in), dimension(ilga,leva) :: rhoa !< Air density \f$[kg/m^3]\f$
  real, intent(in), dimension(ilga,leva) :: szclf !< Cloud fraction
  real, intent(in), dimension(ilga,leva) :: szmlwc !< Cloud liquid water mass mixing ratio in cloudy portion of grid cell \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva) :: svf !< Supersaturation
  real, intent(in), dimension(ilga,leva) :: vitrm !< Pressure in \f$kg/m^2\f$
  real, intent(in), dimension(ilga,leva,kext) :: pecdnc !< cloud droplet number externally mixed aerosol
  real, intent(in), dimension(ilga,leva) :: picdnc !< cloud droplet number internally mixed aerosol
  real, intent(in), dimension(ilga,leva) :: pirci !< critical droplet radius internally mixed aerosol
  real, intent(in), dimension(ilga,leva,isaext) :: pemas !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: penum !< Aerosol number concentration for externally mixed aerosol \f$[1/kg]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: pen0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pephi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pepsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pephis0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections for externally mixed aerosol
  real, intent(in), dimension(ilga,leva,isaext) :: pedphi0 !< Dry particle radius in the centres of the size sections for externally mixed aerosol \f$[m]\f$
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pimas !< Aerosol (dry) mass concentration for internally mixed aerosol \f$[kg/kg]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pinum !< Aerosol number concentration for internally mixed aerosol \f$[1/kg]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: pin0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piphi0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piphis0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections for internally mixed aerosol
  real, intent(in), dimension(ilga,leva,isaint) :: pidphi0 !< Dry particle radius in the centres of the size sections for internally mixed aerosol \f$[m]\f$
  real, intent(in), dimension(ilga,leva,isaint) :: piddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  real, intent(in), dimension(ilga,leva,isaint,kints) :: pifrcs !< Aerosol (dry) mass fraction of salts for internally mixed aerosol
  !
  logical, dimension(ilga,leva) :: kcldf !<
  real, dimension(ilga,leva) :: rads !<
  real, dimension(ilga,leva) :: awgt !<
  real, dimension(ilga,leva) :: sv !<
  real, dimension(ilga,leva) :: rhta !<
  integer, dimension(kext) :: peinds !<
  integer, dimension(kext) :: peinde !<
  integer, parameter :: nct=5 ! number of diagnosed cn categories
  real, dimension(ilga,leva,kext,nct) :: peradc !<
  real, dimension(ilga,leva,nct) :: piradc !<
  real, dimension(ilga,leva,kext) :: cecdnc !<
  real, dimension(ilga,leva,kext) :: cercit !<
  real, dimension(ilga,leva)   :: cicdnc !<
  real, dimension(ilga,leva)   :: circit !<
  real, dimension(ilga,leva,isextb) :: cerc !<
  real, dimension(ilga,leva,isextb) :: cesc !<
  real, dimension(ilga,leva,isintb) :: circ !<
  real, dimension(ilga,leva,isintb) :: cisc !<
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
  real, dimension(ilga,leva,isaint) :: piwetrc !< Radius for wet internally mixed aerosol particles
  real, dimension(ilga,leva,isaint,kints) :: pimol !<
  real, dimension(ilga,leva)        :: emcdnc  !< diagnostic empirical CDNC concentration (drops/cm**3)
  real, dimension(ilga,leva,isextb) :: ceddnis !< Density of insoluble material for externally mixed aerosol types \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isextb) :: ceddnsl !< Dry particle densities (externally mixed aerosols) for soluble aerosol \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isextb) :: cenuio !< Number of ions in solution for externally mixed aerosol
  real, dimension(ilga,leva,isextb) :: cemolw !< Molecular weight of ions in solution for externally mixed aerosol types \f$[kg/mol]\f$
  real, dimension(ilga,leva,isextb) :: cekappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, dimension(ilga,leva,isextb) :: ceepsm !< Fraction of soluble mass for externally mixed aerosol types
  real, dimension(ilga,leva,isextb) :: cewetrb !< Radius for wet externally mixed aerosol particles
  real, dimension(ilga,leva,isextb) :: ceddnc !<
  real, dimension(ilga,leva,isintb) :: ciddnis !< Dry particle densities (internally mixed aerosols) for insoluble aerosol fractions \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isintb) :: ciddnsl !< Dry particle densities (internally mixed aerosols) for soluble aerosol fractions \f$[kg/m^3]\f$
  real, dimension(ilga,leva,isintb) :: cinuio !< Number of ions in solution for internally mixed aerosol
  real, dimension(ilga,leva,isintb) :: cimolw !< Molecular weight of ions in solution for internally mixed aerosol types \f$[kg/mol]\f$
  real, dimension(ilga,leva,isintb) :: cikappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, dimension(ilga,leva,isintb) :: ciepsm !< Fraction of soluble mass for internally mixed aerosol types
  real, dimension(ilga,leva,isintb) :: ciwetrb !< Radius for wet internally mixed aerosol particles
  real, dimension(ilga,leva,isintb) :: ciddnc !<
  integer :: is !<
  integer :: kx !<
  integer :: kxm !<
  integer :: nc !<
  integer :: l !<
  integer :: il !<
  real :: rmax !<
  !
  real, dimension(nct), parameter :: radc0 = &  ! droplet radius threshold
                                        [0., 10.e-09, 25.e-09, 50.e-09, 100.e-09]
  !
  !-----------------------------------------------------------------------
  !     * for externally mixed aerosol, determine the size section
  !     * range for each individual type.
  !
  if (isaext > 0) then
    is=1
    kx=sextf%isaer(is)%ityp
    peinds(kx)=is
    do is=2,isaext
      kx=sextf%isaer(is)%ityp
      kxm=sextf%isaer(is-1)%ityp
      if (kx/=kxm) then
        peinds(kx)=is
        peinde(kxm)=is-1
      end if
    end do
    is=isaext
    kx=sextf%isaer(is)%ityp
    peinde(kx)=is
  end if
  !
  !-----------------------------------------------------------------------
  !     * aerosol number concentration for dry droplet size thresholds.
  !
  if (isaext > 0) then
    do nc=1,nct
      peradc(:,:,:,nc)=radc0(nc)
    end do
  end if
  if (isaint > 0) then
    do nc=1,nct
      piradc(:,:,nc)=radc0(nc)
    end do
  end if
  call cndiag (cnt,cn20,cn50,cn100,cn200,peradc,piradc, &
                   pen0,pephi0,pepsi,pephis0,pedphi0, &
                   pin0,piphi0,pipsi,piphis0,pidphi0, &
                   peinds,peinde,nct,ilga,leva)
  cnt   =cnt   *rhoa*1.e-06
  cn20  =cn20  *rhoa*1.e-06
  cn50  =cn50  *rhoa*1.e-06
  cn100 =cn100 *rhoa*1.e-06
  cn200 =cn200 *rhoa*1.e-06
  !
  !     * aerosol number concentration for wet droplet size thresholds
  !     * at 60% relative humidity.
  !
  rhta=0.6
  call sdaprop (pewetrc,pekappa,penuio,pemolw,peddnsl,peddnis,peepsm,piwetrc, &
                    pikappa,pinuio,pimolw,piddnsl,piddnis,piepsm,pimol, &
                    pen0,pephi0,pepsi,peddn,pin0,piphi0,pipsi,pifrcs, &
                    ta,rhta,ilga,leva)   
  if (isaext > 0) then
    do nc=1,nct
      do kx=1,kext
        rads(:,:)=pedryrb(peinds(kx))*pewetrc(:,:,peinds(kx)) &
                     /pedryrc(peinds(kx))
        where (radc0(nc) < rads(:,:) )
          peradc(:,:,kx,nc)=pedryrb(peinds(kx))
        else where (radc0(nc) < pewetrc(:,:,peinds(kx)) )
          peradc(:,:,kx,nc)=radc0(nc)*pedryrc(peinds(kx)) &
                               /pewetrc(:,:,peinds(kx))
        end where
        do is=peinds(kx),peinde(kx)-1
          where (radc0(nc) >= pewetrc(:,:,is) &
              .and. radc0(nc)  < pewetrc(:,:,is+1) )
            awgt(:,:)=(radc0(nc)-pewetrc(:,:,is)) &
                         /(pewetrc(:,:,is+1)-pewetrc(:,:,is))
            peradc(:,:,kx,nc)=(1.-awgt(:,:))*pedryrc(is) &
                                 +awgt(:,:)*pedryrc(is+1)
          end where
        end do
        rads(:,:)=pedryrb(peinde(kx))*pewetrc(:,:,peinde(kx)) &
                     /pedryrc(peinde(kx))
        where (radc0(nc) >= rads(:,:) )
          peradc(:,:,kx,nc)=pedryrb(peinde(kx))
        else where (radc0(nc) >= pewetrc(:,:,peinde(kx)) )
          peradc(:,:,kx,nc)=radc0(nc)*pedryrc(peinde(kx)) &
                               /pewetrc(:,:,peinde(kx))
        end where
      end do
    end do
  end if
  if (isaint > 0) then
    do nc=1,nct
      rads(:,:)=pidryrb(1)*piwetrc(:,:,1)/pidryrc(1)
      where (radc0(nc) < rads(:,:) )
        piradc(:,:,nc)=pidryrb(1)
      else where (radc0(nc) < piwetrc(:,:,1) )
        piradc(:,:,nc)=radc0(nc)*pidryrc(1)/piwetrc(:,:,1)
      end where
      do is=1,isaint-1
        where (radc0(nc) >= piwetrc(:,:,is) &
            .and. radc0(nc)  < piwetrc(:,:,is+1) )
          awgt(:,:)=(radc0(nc)-piwetrc(:,:,is)) &
                       /(piwetrc(:,:,is+1)-piwetrc(:,:,is))
          piradc(:,:,nc)=(1.-awgt(:,:))*pidryrc(is) &
                                +awgt(:,:)*pidryrc(is+1)
        end where
      end do
      rads(:,:)=pidryrb(isaintb)*piwetrc(:,:,isaint) &
                   /pidryrc(isaint)
      where (radc0(nc) >= rads(:,:) )
        piradc(:,:,nc)=pidryrb(isaintb)
      else where (radc0(nc) >= piwetrc(:,:,isaint) )
        piradc(:,:,nc)=radc0(nc)*pidryrc(isaint) &
                          /piwetrc(:,:,isaint)
      end where
    end do
  end if
  call cndiag (cntw,cn20w,cn50w,cn100w,cn200w,peradc,piradc, &
                   pen0,pephi0,pepsi,pephis0,pedphi0, &
                   pin0,piphi0,pipsi,piphis0,pidphi0, &
                   peinds,peinde,nct,ilga,leva)
  cntw  =cntw  *rhoa*1.e-06
  cn20w =cn20w *rhoa*1.e-06
  cn50w =cn50w *rhoa*1.e-06
  cn100w=cn100w*rhoa*1.e-06
  cn200w=cn200w*rhoa*1.e-06
  !
  !-----------------------------------------------------------------------
  !     * aerosol mass concentrations.
  !
  call amdiag(acas,acoa,acbc,acno3,acnh4,acss,acmd,acslt,pemas,pimas, &
                  pifrc,pifrcs,rhoa,ilga,leva)
  !
  !-----------------------------------------------------------------------
  !     * cloud indicator flag.
  !
  where ( (1.-szclf) < zcthr .and. szmlwc > ysmall)
    kcldf=.true.
  else where
    kcldf=.false.
  end where
  !
  !     * diagnose supersaturation.
  !
  where (kcldf)
    sups=svf
  else where
    sups=0.
  end where
  !
  !     * diagnose critical radius and cloud droplet number.
  !
  vccn=0.
  ccn=0.
  rcri=0.
  if (kext > 0) then
    do kx=1,kext
      where (kcldf)
        ccn=ccn+pecdnc(:,:,kx)*rhoa*1.e-06
      end where
      do l=1,leva
        do il=1,ilga
          if (kcldf(il,l) ) then
            vccn(il)=vccn(il)+vitrm(il,l)*pecdnc(il,l,kx)*1.e-06
          end if
        end do
      end do
    end do
  end if
  if (kint > 0) then
    rmax=pidryr(isaint)%vr
    where (kcldf .and. pirci < rmax)
      rcri=rcri+pirci*1.e+06
    end where
    where (kcldf)
      ccn=ccn+picdnc*rhoa*1.e-06
    end where
    do l=1,leva
      do il=1,ilga
        if (kcldf(il,l) ) then
          vccn(il)=vccn(il)+vitrm(il,l)*picdnc(il,l)*1.e-06
        end if
      end do
    end do
  end if

  !
  !-----------------------------------------------------------------------
  !     * aerosol microphysical parameters for ccn calculations.
  !
  call scmicp (ceddnc,ciddnc,ceddnsl,ciddnsl,ceddnis,ciddnis,cenuio,cinuio, &
                   cekappa,cikappa,ceepsm,ciepsm,cemolw,cimolw,ciwetrb,cewetrb, &
                   peddn,piddn,peddnsl,piddnsl,peddnis,piddnis,penuio,pinuio, &
                   pekappa,pikappa,peepsm,piepsm,pemolw,pimolw,piwetrc,pewetrc,  &
                   ilga,leva)
  !
  !     * calculate ccn concentrations for 0.2% supersaturation.
  !
  sv=svref
  call ccnpar(cerc,cesc,circ,cisc,ta,ceddnsl,ceddnis, &
                  cenuio,cekappa,cemolw,ciddnsl,ciddnis,cinuio, &
                  cikappa,cimolw,ciepsm,sv,ilga,leva, &
                  iexkap,iinkap)
  call cncdnca(cecdnc,cercit,cicdnc,circit,cewetrb,cerc,cesc, &
                   ciwetrb,circ,cisc,pen0,pephi0,pepsi,pephis0, &
                   pedphi0,pin0,piphi0,pipsi,piphis0,pidphi0,sv, &
                   ilga,leva)
  !
  !     * save results.
  !
  cc02=0.
  if (kext > 0) then
    do kx=1,kext
      cc02=cc02+cecdnc(:,:,kx)*rhoa*1.e-06
    end do
  end if
  if (kint > 0) then
    cc02=cc02+cicdnc*rhoa*1.e-06
  end if
  !
  !     * calculate ccn concentrations for 0.4% supersaturation.
  !
  sv=0.004
  call ccnpar(cerc,cesc,circ,cisc,ta,ceddnsl,ceddnis, &
                  cenuio,cekappa,cemolw,ciddnsl,ciddnis,cinuio, &
                  cikappa,cimolw,ciepsm,sv,ilga,leva, &
                  iexkap,iinkap)
  call cncdnca(cecdnc,cercit,cicdnc,circit,cewetrb,cerc,cesc, &
                   ciwetrb,circ,cisc,pen0,pephi0,pepsi,pephis0, &
                   pedphi0,pin0,piphi0,pipsi,piphis0,pidphi0,sv, &
                   ilga,leva)
  !
  !     * save results.
  !
  cc04=0.
  if (kext > 0) then
    do kx=1,kext
      cc04=cc04+cecdnc(:,:,kx)*rhoa*1.e-06
    end do
  end if
  if (kint > 0) then
    cc04=cc04+cicdnc*rhoa*1.e-06
  end if
  !
  !     * calculate ccn concentrations for 0.8% supersaturation.
  !
  sv=0.008
  call ccnpar(cerc,cesc,circ,cisc,ta,ceddnsl,ceddnis, &
                  cenuio,cekappa,cemolw,ciddnsl,ciddnis,cinuio, &
                  cikappa,cimolw,ciepsm,sv,ilga,leva, &
                  iexkap,iinkap)
  call cncdnca(cecdnc,cercit,cicdnc,circit,cewetrb,cerc,cesc, &
                   ciwetrb,circ,cisc,pen0,pephi0,pepsi,pephis0, &
                   pedphi0,pin0,piphi0,pipsi,piphis0,pidphi0,sv, &
                   ilga,leva)
  !
  !     * save results.
  !
  cc08=0.
  if (kext > 0) then
    do kx=1,kext
      cc08=cc08+cecdnc(:,:,kx)*rhoa*1.e-06
    end do
  end if
  if (kint > 0) then
    cc08=cc08+cicdnc*rhoa*1.e-06
  end if
  !
  !     * calculate ccn concentrations for 1.6% supersaturation.
  !
  sv=0.016
  call ccnpar(cerc,cesc,circ,cisc,ta,ceddnsl,ceddnis, &
                  cenuio,cekappa,cemolw,ciddnsl,ciddnis,cinuio, &
                  cikappa,cimolw,ciepsm,sv,ilga,leva, &
                  iexkap,iinkap)
  call cncdnca(cecdnc,cercit,cicdnc,circit,cewetrb,cerc,cesc, &
                   ciwetrb,circ,cisc,pen0,pephi0,pepsi,pephis0, &
                   pedphi0,pin0,piphi0,pipsi,piphis0,pidphi0,sv, &
                   ilga,leva)
  !
  !     * save results.
  !
  cc16=0.
  if (kext > 0) then
    do kx=1,kext
      cc16=cc16+cecdnc(:,:,kx)*rhoa*1.e-06
    end do
  end if
  if (kint > 0) then
    cc16=cc16+cicdnc*rhoa*1.e-06
  end if
  !
  !-----------------------------------------------------------------------
  !     * cloud droplet number based on semi-empirical relationship
  !     * (old method).
  !
  call cdncem(emcdnc,pemas,pepsi,pimas,pipsi,pifrc, &
                  rhoa,ilga,leva)
  vcne=0.
  where (kcldf)
    ccne=emcdnc ! drops per cm**3
  else where
    ccne=0.
  end where
  do l=1,leva
    do il=1,ilga
      if (kcldf(il,l) ) then
        vcne(il)=vcne(il)+vitrm(il,l)*emcdnc(il,l)/rhoa(il,l)
      end if
    end do
  end do
  !
  return
end subroutine pamdi
