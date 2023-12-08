!> \file
!> \brief Calculation of dry aerosol densities, number of dissolved ions,
!>       their molecular weight, and mass fraction of soluble material
!>       for internally mixed aerosol for purpose of aerosol activation
!>       calculations. Only sub-sections with potentially at least one
!>       soluble species are considered.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine scmicp(ceddnc,ciddnc,ceddnsl,ciddnsl,ceddnis,ciddnis,cenuio,cinuio, &
                       cekappa,cikappa,ceepsm,ciepsm,cemolw,cimolw,ciwetrb,cewetrb, &
                       peddn,piddn,peddnsl,piddnsl,peddnis,piddnis,penuio,pinuio, &
                       pekappa,pikappa,peepsm,piepsm,pemolw,pimolw,piwetrc,pewetrc,  &
                       ilga,leva)
  !
  use scparm, only : cedryrb,cidryrb,isesc,isextb,isint,isintb
  use sdparm, only : aextf,aintf,isaext,isaint,iswext,iswint,kint, &
                     pedryrc,pidryrc,sextf,sintf,yna,ytiny,ysmall
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in), dimension(ilga,leva,isaext) :: pewetrc !< Total/wet paricle radius \f$[m]\f$, external mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piwetrc !< Total/wet paricle radius \f$[m]\f$, internal mixture
  real, intent(in), dimension(ilga,leva,isaext) :: pekappa !<
  real, intent(in), dimension(ilga,leva,isaint) :: pikappa !<
  real, intent(in), dimension(ilga,leva,isaext) :: penuio !<
  real, intent(in), dimension(ilga,leva,isaint) :: pinuio !<
  real, intent(in), dimension(ilga,leva,isaext) :: pemolw !<
  real, intent(in), dimension(ilga,leva,isaint) :: pimolw !<
  real, intent(in), dimension(ilga,leva,isaext) :: peepsm !<
  real, intent(in), dimension(ilga,leva,isaint) :: piepsm !<
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piddn !< Density of dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, intent(in), dimension(ilga,leva,isaext) :: peddnsl !< Density of soluble dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piddnsl !< Density of soluble dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, intent(in), dimension(ilga,leva,isaext) :: peddnis !< Density of insoluble dry aerosol particle \f$[kg/m^3]\f$, external mixture
  real, intent(in), dimension(ilga,leva,isaint) :: piddnis !< Density of insoluble dry aerosol particle \f$[kg/m^3]\f$, internal mixture
  real, intent(out), dimension(ilga,leva,isintb) :: ciddnc !<
  real, intent(out), dimension(ilga,leva,isintb) :: ciddnsl !< Dry particle densities (internally mixed aerosols) for soluble aerosol fractions \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva,isintb) :: ciddnis !< Dry particle densities (internally mixed aerosols) for insoluble aerosol fractions \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva,isintb) :: cinuio !< Number of ions in solution for internally mixed aerosol
  real, intent(out), dimension(ilga,leva,isintb) :: cikappa !< Kappa parameter (aerosol hygroscopicity) for internally mixed aerosol
  real, intent(out), dimension(ilga,leva,isintb) :: ciepsm !< Fraction of soluble mass for internally mixed aerosol types
  real, intent(out), dimension(ilga,leva,isintb) :: cimolw !< Molecular weight of ions in solution for internally mixed aerosol types \f$[kg/mol]\f$
  real, intent(out), dimension(ilga,leva,isintb) :: ciwetrb !< Radius for wet internally mixed aerosol particles
  real, intent(out), dimension(ilga,leva,isextb) :: ceddnc !<
  real, intent(out), dimension(ilga,leva,isextb) :: ceddnsl !< Dry particle densities (externally mixed aerosols) for soluble aerosol fractions \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva,isextb) :: ceddnis !< Dry particle densities (externally mixed aerosols) for insoluble aerosol fractions \f$[kg/m^3]\f$
  real, intent(out), dimension(ilga,leva,isextb) :: cenuio !< Number of ions in solution for externally mixed aerosol
  real, intent(out), dimension(ilga,leva,isextb) :: cekappa !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
  real, intent(out), dimension(ilga,leva,isextb) :: ceepsm !< Fraction of soluble mass for externally mixed aerosol types
  real, intent(out), dimension(ilga,leva,isextb) :: cemolw !< Molecular weight of ions in solution for externally mixed aerosol types \f$[kg/mol]\f$
  real, intent(out), dimension(ilga,leva,isextb) :: cewetrb !< Radius for wet externally mixed aerosol particles
  !
  !     internal work variables
  !
  real, dimension(ilga,leva) :: grwthf !<
  integer :: il !<
  integer :: is !<
  integer :: isi !<
  integer :: iss !<
  integer :: ise !<
  integer :: isc !<
  integer :: l !<
  integer :: ist !<
  integer :: istt !<
  integer :: kxp !<
  integer :: kx !<
  integer :: kxt !<
  integer :: ism !<
  !
  !-----------------------------------------------------------------------
  !
  !
  !     * calculate densities for externally mixed aerosol types at
  !     * centres of sub-sections, from linear interpolation.
  !
  if (isextb > 0) then
    isc=0
    do is=1,iswext-1
      kx=sextf%iswet(is)%ityp
      kxp=sextf%iswet(is+1)%ityp
      isi=sextf%iswet(is)%is
      do ist=1,isesc
        isc=isc+1
        ceddnc (:,:,isc)=peddn (:,:,isi)
        ceddnsl(:,:,isc)=peddnsl(:,:,isi)
        ceddnis(:,:,isc)=peddnis(:,:,isi)
        cekappa(:,:,isc)=pekappa(:,:,isi)
        cenuio (:,:,isc)=penuio (:,:,isi)
        ceepsm (:,:,isc)=peepsm (:,:,isi)
        cemolw (:,:,isc)=pemolw (:,:,isi)
      end do
      if (kxp /= kx) then
        isc=isc+1
        ceddnc (:,:,isc)=peddn (:,:,isi)
        ceddnsl(:,:,isc)=peddnsl(:,:,isi)
        ceddnis(:,:,isc)=peddnis(:,:,isi)
        cekappa(:,:,isc)=pekappa(:,:,isi)
        cenuio (:,:,isc)=penuio (:,:,isi)
        ceepsm (:,:,isc)=peepsm (:,:,isi)
        cemolw (:,:,isc)=pemolw (:,:,isi)
      end if
    end do
    isi=sextf%iswet(iswext)%is
    do ist=1,isesc
      isc=isc+1
      ceddnc (:,:,isc)=peddn (:,:,isi)
      ceddnsl(:,:,isc)=peddnsl(:,:,isi)
      ceddnis(:,:,isc)=peddnis(:,:,isi)
      cekappa(:,:,isc)=pekappa(:,:,isi)
      cenuio (:,:,isc)=penuio (:,:,isi)
      ceepsm (:,:,isc)=peepsm (:,:,isi)
      cemolw (:,:,isc)=pemolw (:,:,isi)
    end do
    isc=isc+1
    ceddnc (:,:,isc)=peddn (:,:,isi)
    ceddnsl(:,:,isc)=peddnsl(:,:,isi)
    ceddnis(:,:,isc)=peddnis(:,:,isi)
    cekappa(:,:,isc)=pekappa(:,:,isi)
    cenuio (:,:,isc)=penuio (:,:,isi)
    ceepsm (:,:,isc)=peepsm (:,:,isi)
    cemolw (:,:,isc)=pemolw (:,:,isi)
  end if
  if (isintb > 0) then
    isc=0
    do is=1,iswint
      isi=sintf%iswet(is)%isi
      do ist=1,isesc
        isc=isc+1
        ciddnc (:,:,isc)=piddn (:,:,isi)
        ciddnsl(:,:,isc)=piddnsl(:,:,isi)
        ciddnis(:,:,isc)=piddnis(:,:,isi)
        cikappa(:,:,isc)=pikappa(:,:,isi)
        cinuio (:,:,isc)=pinuio (:,:,isi)
        ciepsm (:,:,isc)=piepsm (:,:,isi)
        cimolw (:,:,isc)=pimolw (:,:,isi)
      end do
    end do
    isc=isc+1
    ciddnc (:,:,isc)=piddn (:,:,isi)
    ciddnsl(:,:,isc)=piddnsl(:,:,isi)
    ciddnis(:,:,isc)=piddnis(:,:,isi)
    cikappa(:,:,isc)=pikappa(:,:,isi)
    cinuio (:,:,isc)=pinuio (:,:,isi)
    ciepsm (:,:,isc)=piepsm (:,:,isi)
    cimolw (:,:,isc)=pimolw (:,:,isi)
  end if
  !
  !     * supersaturation.
  !
  !      ysmall2=1.e-06
  !      where ( abs(sv) >= ysmall2)
  !        svt=sv
  !      else where
  !        svt=-ysmall2
  !      end where
  !
  !     * equilibrium particle sizes for given superaturation.
  !
  !      if ( isextb > 0) then
  !        call equis(cewetrb,cedryrb,cebk,ak,svt,ilga,leva,isextb)
  !      end if
  !      if ( isintb > 0) then
  !        call equis(ciwetrb,cidryrb,cebk,ak,svt,ilga,leva,isintb)
  !      end if
  !      if ( isextb > 0) then
  !        do is=1,isextb
  !          cewetrb(:,:,is)=2.*cedryrb(is)
  !        end do
  !      end if
  !      if ( isintb > 0) then
  !        do is=1,isintb
  !          ciwetrb(:,:,is)=2.*cidryrb(is)
  !        end do
  !      end if
  !
  !     * equilibrium particle sizes for undersaturated conditions.
  !     * simply apply the same growth factor within each pla section
  !     * in calculation of particle sizes at boundaries of smaller
  !     * sections.
  !
  if (isextb > 0) then
    isc=0
    do is=1,iswext-1
      isi=sextf%iswet(is)%is
      kx =sextf%iswet(is)%ityp
      kxp=sextf%iswet(is+1)%ityp
      grwthf=pewetrc(:,:,isi)/pedryrc(isi)
      do ist=1,isesc
        isc=isc+1
        cewetrb(:,:,isc)=grwthf*cedryrb(isc)
      end do
      if (kxp /= kx) then
        isc=isc+1
        cewetrb(:,:,isc)=grwthf*cedryrb(isc)
      end if
    end do
    is=iswext
    isi=sextf%iswet(is)%is
    grwthf=pewetrc(:,:,isi)/pedryrc(isi)
    do ist=1,isesc
      isc=isc+1
      cewetrb(:,:,isc)=grwthf*cedryrb(isc)
    end do
    isc=isc+1
    cewetrb(:,:,isc)=grwthf*cedryrb(isc)
  end if
  if (isintb > 0) then
    isc=0
    do is=1,iswint
      grwthf=piwetrc(:,:,is)/pidryrc(is)
      do ist=1,isesc
        isc=isc+1
        ciwetrb(:,:,isc)=grwthf*cidryrb(isc)
      end do
    end do
    is=iswint
    grwthf=piwetrc(:,:,is)/pidryrc(is)
    isc=isc+1
    ciwetrb(:,:,isc)=grwthf*cidryrb(isc)
  end if
  !
  return
end subroutine scmicp
