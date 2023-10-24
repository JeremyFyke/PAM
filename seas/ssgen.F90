!> \file
!> \brief Sea salt generation
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine ssgen (pedndt,pedmdt,pidfdt,pidndt,pidmdt,pemas, &
                        penum,pimas,pinum,pedphi0,pephis0,pidphi0, &
                        piphis0,pifrc,piddn,zspd,focn, &
                        sicn,dt,sicn_crt,ilga,leva)
  !
  use sdparm, only : aextf,aintf,iexss,iinss,isaext,isaint,isextss,isintss, &
                         kext,kextss,kint,kintss,yna,ytiny
  !
  implicit none
  !
  real, intent(in) :: dt !< Model time step \f$[s]\f$
  real, intent(in) :: sicn_crt !< Critical sea ice fraction
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in),  dimension(ilga,leva,isaext) :: pedphi0 !< Section size parameter for externally mixed aerosol
  real, intent(in),  dimension(ilga,leva,isaext) :: pephis0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of
  !< the size sections for externally mixed aerosol
  real, intent(in),  dimension(ilga,leva,isaint) :: pidphi0 !< Section size parameter for internally mixed
  !< aerosol
  real, intent(in),  dimension(ilga,leva,isaint) :: piphis0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of
  !< the size sections for internally mixed aerosol
  real, intent(in),  dimension(ilga,leva,isaint) :: pimas !< Aerosol (dry) mass concentration for internally mixed
  !< aerosol \f$[kg/kg]\f$
  real, intent(in),  dimension(ilga,leva,isaint) :: pinum !< Aerosol number concentration for internally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(in),  dimension(ilga,leva,isaint) :: piddn !< (Dry) density for internally mixed aerosol particles
  !< \f$[kg/m^3]\f$
  real, intent(in),  dimension(ilga,leva,isaext) :: pemas !< Aerosol (dry) mass concentration for externally mixed
  !< aerosol \f$[kg/kg]\f$
  real, intent(in),  dimension(ilga,leva,isaext) :: penum !< Aerosol number concentration for externally mixed
  !< aerosol \f$[1/kg]\f$
  real, intent(in),  dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  real, intent(in),  dimension(ilga) :: zspd !< Surface wind speed \f$[m/s]\f$
  real, intent(in),  dimension(ilga) :: focn !< Fraction of ocean
  real, intent(in),  dimension(ilga) :: sicn !< Fraction of sea ice
  real, intent(out), dimension(ilga,leva,isaext) :: pedndt !< Number tendency, external mixture \f$[1/kg/s]\f$
  real, intent(out), dimension(ilga,leva,isaext) :: pedmdt !< Mass tendency, external mixture \f$[kg/kg/s]\f$
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !< Number tendency, internal mixture \f$[1/kg/s]\f$
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !< Mass tendency, internal mixture \f$[kg/kg/s]\f$
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !< Aerosol species mass fraction tendency internal
  !< mixture \f$[1/s]\f$
  !
  real, dimension(ilga,isextss)   :: aephi0 !<
  real, dimension(ilga,isextss)   :: aen0 !<
  real, dimension(ilga,isextss)   :: aepsi !<
  real, dimension(ilga,isintss)   :: aiphi0 !<
  real, dimension(ilga,isintss)   :: ain0 !<
  real, dimension(ilga,isintss)   :: aipsi !<
  real, dimension(ilga,1,isextss) :: bephi0 !<
  real, dimension(ilga,1,isextss) :: ben0 !<
  real, dimension(ilga,1,isextss) :: bepsi !<
  real, dimension(ilga,1,isextss) :: beddn !<
  real, dimension(ilga,1,isextss) :: bedphi0 !<
  real, dimension(ilga,1,isextss) :: bephis0 !<
  real, dimension(ilga,1,isextss) :: benum !<
  real, dimension(ilga,1,isextss) :: bemas !<
  real, dimension(ilga,1,isintss) :: biphi0 !<
  real, dimension(ilga,1,isintss) :: bin0 !<
  real, dimension(ilga,1,isintss) :: bipsi !<
  real, dimension(ilga,1,isintss) :: biddn !<
  real, dimension(ilga,1,isintss) :: bidphi0 !<
  real, dimension(ilga,1,isintss) :: biphis0 !<
  real, dimension(ilga,1,isintss) :: binum !<
  real, dimension(ilga,1,isintss) :: bimas !<
  real, dimension(ilga,isintss)   :: cimast !<
  real, dimension(ilga,isintss)   :: cinumt !<
  real, dimension(ilga,isintss,kint) :: cimaf !<
  real, dimension(ilga) :: fwat !<
  !
  !     internal work variables
  !
  integer :: il !<
  integer :: is !<
  integer :: iss !<
  !
  !-----------------------------------------------------------------------
  !
  if (kext > 0) then
    pedndt=0.
    pedmdt=0.
  end if
  if (kint > 0) then
    pidndt=0.
    pidmdt=0.
    pidfdt=0.
  end if
  !
  !     sea salt equilibrium size distributions
  !
  fwat=0.
  do il=1,ilga
    if (sicn(il) < sicn_crt) then
      fwat(il)=focn(il)*(1.-sicn(il))
    end if
  end do
  if (kextss > 0) then
    call ssfcc(aen0,aephi0,aepsi,zspd,fwat,ilga,isextss)
  end if
  if (kintss > 0) then
    call ssfcc(ain0,aiphi0,aipsi,zspd,fwat,ilga,isintss)
  end if
  !
  !     convert results
  !
  if (kextss > 0) then
    ben0   (:,1,:)=aen0 (:,:)
    bephi0 (:,1,:)=aephi0(:,:)
    bepsi  (:,1,:)=aepsi (:,:)
    do is=1,isextss
      iss = iexss(is)
      beddn  (:,1,is)=aextf%tp(kextss)%dens
      bedphi0(:,1,is)=pedphi0(:,leva,iss)
      bephis0(:,1,is)=pephis0(:,leva,iss)
    end do
  end if
  if (kintss > 0) then
    bin0   (:,1,:)=ain0 (:,:)
    biphi0 (:,1,:)=aiphi0(:,:)
    bipsi  (:,1,:)=aipsi (:,:)
    do is=1,isintss
      iss = iinss(is)
      biddn  (:,1,is)=aintf%tp(kintss)%dens
      bidphi0(:,1,is)=pidphi0(:,leva,iss)
      biphis0(:,1,is)=piphis0(:,leva,iss)
    end do
  end if
  !
  !     mass and number concentrations
  !
  if (kextss > 0) then
    call pla2nm(benum,bemas,ben0,bephi0,bepsi,bephis0,bedphi0, &
                    beddn,ilga,1,isextss)
  end if
  if (kintss > 0) then
    call pla2nm(binum,bimas,bin0,biphi0,bipsi,biphis0,bidphi0, &
                    biddn,ilga,1,isintss)
  end if
  !
  !     mass and number tendencies for externally mixed aerosol.
  !
  do is=1,isextss
    iss = iexss(is)
    do il=1,ilga
      if (abs(benum(il,1,is)-yna) > ytiny &
          .and. abs(bemas(il,1,is)-yna) > ytiny) then
        pedndt(il,leva,iss)=fwat(il)*(benum(il,1,is)-penum(il,leva,iss))/dt
        pedmdt(il,leva,iss)=fwat(il)*(bemas(il,1,is)-pemas(il,leva,iss))/dt
      end if
    end do
  end do
  !
  !     total aerosol mass and number for internally mixed types of
  !     aerosol after extraction of sea salt for initial aerosol
  !     size distributions.\n
  !     the implicit assumption for the change in aerosol number is
  !     that the aerosol number for each species is proportional to
  !     the volume fraction of the species.
  !
  if (kintss > 0) then
    do is=1,isintss
      iss = iinss(is)
      cimast(:,is)=pimas(:,leva,iss)
      cinumt(:,is)=pinum(:,leva,iss)
    end do
    do is=1,isintss
      iss = iinss(is)
      do il=1,ilga
        if (abs(binum(il,1,is)-yna) > ytiny &
            .and. abs(bimas(il,1,is)-yna) > ytiny) then
          cimast(il,is)=cimast(il,is) &
              -pifrc(il,leva,iss,kintss)*pimas(il,leva,iss)
          cinumt(il,is)=cinumt(il,is) &
             -pinum(il,leva,iss)*(pifrc(il,leva,iinss(is),kintss) &
                       *piddn(il,leva,iss)/aintf%tp(kintss)%dens)
          cimast(il,is)=max(cimast(il,is),0.)
          cinumt(il,is)=max(cinumt(il,is),0.)
        end if
      end do
    end do
  !
  !     get total aerosol mass and number after addition of equilibrium
  !     sea salt aerosol concentrations.
  !
    do is=1,isintss
      do il=1,ilga
        if (abs(binum(il,1,is)-yna) > ytiny &
            .and. abs(bimas(il,1,is)-yna) > ytiny) then
          cimast(il,is)=cimast(il,is)+bimas(il,1,is)
          cinumt(il,is)=cinumt(il,is)+binum(il,1,is)
        end if
      end do
    end do
  !
  !
  !     adjust total concentrations after emission of sea salt to
  !     account for lack of emissions from non-ocean fraction of grid cell.
  !
    do is=1,isintss
      iss = iinss(is)
      cimast(:,is)=(1.-fwat(:))*pimas(:,leva,iss) + fwat(:)*cimast(:,is)
      cinumt(:,is)=(1.-fwat(:))*pinum(:,leva,iss) + fwat(:)*cinumt(:,is)
    end do
  !
  !     get new sea salt mass fraction for internally mixed types of
  !     aerosol.
  !
    do is=1,isintss
      iss = iinss(is)
      do il=1,ilga
        cimaf(il,is,:)=pifrc(il,leva,iss,:)
        if (cimast(il,is) > ytiny &
            .and. abs(binum(il,1,is)-yna) > ytiny &
            .and. abs(bimas(il,1,is)-yna) > ytiny) then
          cimaf(il,is,:)=cimaf(il,is,:)*pimas(il,leva,iss)/cimast(il,is)
          cimaf(il,is,kintss)= (1.-fwat(il))*cimaf(il,is,kintss) + &
                                       fwat(il)*bimas(il,1,is)/cimast(il,is)
        end if
      end do
    end do
    !
    !     get mass, number, and mass fraction tendencies for internally
    !     mixed types of aerosol.
    !
    do is=1,isintss
      iss = iinss(is)
      do il=1,ilga
         pidfdt(il,leva,iss,:) = (cimaf(il,is,:) - pifrc(il,leva,iss,:)) / dt
      end do
    end do

    do is=1,isintss
      iss = iinss(is)
      pidndt(:,leva,iss)=(cinumt(:,is)-pinum(:,leva,iss))/dt
      pidmdt(:,leva,iss)=(cimast(:,is)-pimas(:,leva,iss))/dt
    end do
  end if
  !
  return
end subroutine ssgen
!> \file
!! \subsection ssec_details Details
!! PLA parameters are determined for sea salt equilibrium size distributions.
!! These are converted to mass and number concentrations followed by calculation
!! of mass and number tendencies for externally mixed aerosol.
!! \n
!! \n
!! Total aerosol mass and number for internally mixed types of
!! aerosol are determined after extraction of sea salt for initial aerosol
!! size distributions. The implicit assumption for the change
!! in aerosol number is that the aerosol number for each species
!! is proportional to the volume fraction of the species.
!! \n
!! \n
!! Total aerosol mass and number after addition of equilibrium
!! sea salt aerosol concentrations are determined.
!! \n
!! \n
!! Total concentrations are adjusted after emission of sea salt to
!! account for lack of emissions from non-ocean fraction of grid cell.
!! \n
!! \n
!! New sea salt mass fraction for internally mixed types of
!! aerosol is determined
!! \n
!! \n
!! Mass, number, and mass fraction tendencies are determined for internally
!! mixed types of aerosol.
