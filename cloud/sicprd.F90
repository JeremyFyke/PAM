!> \file
!> \brief In-cloud production of sulphate for stratiform clouds.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine sicprd (pidndt,pidmdt,pidfdt,dirsn,dirsm,timass,timassp, &
                         timassa,tiden,tiicrit,pismas,pimas,pinum,pin0,piphi0,pipsi, &
                         piddn,pifrc,dt,ilga,leva,ierr)
  !
  use sdparm, only : aintf,ina,isaint,kint,kints,kintso4,kintnh4,pidphis,piphiss, &
                     ylarge,ytiny,ylarge8
  use fpdef,  only : r8
  !
  implicit none
  !
  real, intent(in) :: dt !< Model time step \f$[s]\f$
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  integer, intent(out) :: ierr !<
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !< Number tendency \f$[1/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !< Mass tendency \f$[kg/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !< Aerosol species mass fraction tendency
  !< \f$[1/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,kint) :: dirsm !<
  real, intent(out), dimension(ilga,leva) :: dirsn !<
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
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !< Aerosol (dry) mass fraction for each aerosol type
  !< for internally mixed aerosol
  real, intent(in), dimension(ilga,leva) :: pismas !<
  real, intent(in), dimension(ilga,leva) :: timass !<
  real, intent(in), dimension(ilga,leva) :: timassp !<
  real, intent(in), dimension(ilga,leva) :: tiden !<
  real, intent(in), dimension(ilga,leva) :: timassa !<
  integer, intent(in), dimension(ilga,leva) :: tiicrit !<

  real, dimension(ilga,leva,isaint) :: timast
  real, dimension(ilga,leva,isaint) :: timasso4
  real, dimension(ilga,leva,isaint,kint) :: tims
  real(r8), dimension(ilga,leva,isaint,kint) :: timst
  real(r8), dimension(ilga,leva,isaint,kint) :: dacnd
  real, dimension(ilga,leva,kint) :: pimtot 
  real, dimension(ilga,leva,isaint) :: tint
  real, dimension(ilga,leva,isaint) :: timt
  real(r8), dimension(ilga,leva,isaint,kint) :: ticar1
  real(r8), dimension(ilga,leva,isaint,kint) :: ticar2
  real(r8), dimension(ilga,leva,isaint) :: ticar1t
  real(r8), dimension(ilga,leva,isaint) :: ticar2t
  real, dimension(ilga,leva,isaint,kint) :: tifrc
  real, dimension(ilga,leva,isaint) :: tidphit
  real, dimension(ilga,leva,isaint) :: tiphist
  integer, dimension(ilga,leva,isaint) :: tii0l 
  integer, dimension(ilga,leva,isaint) :: tii0r
  real(r8), dimension(ilga,leva,isaint) :: tidp0l
  real(r8), dimension(ilga,leva,isaint) :: tidp1l
  real(r8), dimension(ilga,leva,isaint) :: tidp2l
  real(r8), dimension(ilga,leva,isaint) :: tidp3l
  real(r8), dimension(ilga,leva,isaint) :: tidp4l
  real(r8), dimension(ilga,leva,isaint) :: tidp0r
  real(r8), dimension(ilga,leva,isaint) :: tidp1r
  real(r8), dimension(ilga,leva,isaint) :: tidp2r
  real(r8), dimension(ilga,leva,isaint) :: tidp3r
  real(r8), dimension(ilga,leva,isaint) :: tidp4r
  real(r8), dimension(ilga,leva,isaint) :: tidp0s
  real(r8), dimension(ilga,leva,isaint) :: tidp1s
  real(r8), dimension(ilga,leva,isaint) :: tidp2s
  real(r8), dimension(ilga,leva,isaint) :: tidp3s
  real(r8), dimension(ilga,leva,isaint) :: tidp4s
  real, dimension(ilga,leva,isaint+1) :: tidryr 
  real, dimension(ilga,leva,isaint,kint) :: pisclm
  real(r8), dimension(ilga,leva) :: term1
  real(r8), dimension(ilga,leva) :: term2
  real(r8), dimension(ilga,leva) :: term1so4
  real(r8), dimension(ilga,leva) :: term2so4
  real(r8), dimension(ilga,leva,isaint) :: term1s
  real(r8), dimension(ilga,leva,isaint) :: term2s
  real(r8), dimension(ilga,leva) :: term3
  real(r8), dimension(ilga,leva) :: term4
  real(r8) :: term5
  real(r8) :: term6
  real(r8) :: term5so4
  real(r8) :: term6so4
  real(r8), dimension(ilga,leva,kint) :: totm
  real(r8), dimension(ilga,leva) :: totn
  integer, parameter :: imodc=2 !<
  logical, parameter :: krcycl=.true. !< switch fo re-inserting residual aerosol mass and number
                                      !< into the largest size section to ensure that the particles
                                      !< cannot outgrow the simulated size distribution range
  real :: cfn !<
  real :: cfm !<
  integer :: is
  integer :: k
  integer :: kx
  integer :: l
  integer :: il
  integer :: isl
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  if (isaint > 0) then
    pidndt=0.
    pidmdt=0.
    pidfdt=0.
  end if
  ierr=0
  !
  !-----------------------------------------------------------------------
  !     * temporary aerosol fields for sulphate aerosol for dry
  !     * and wet particle sizes for internally mixed aerosol type.
  !
  do is=1,isaint
    do k=1,kint
      tims(:,:,is,k)=pimas(:,:,is) * pifrc(:,:,is,k)
    end do
    tidphit(:,:,is)=pidphis(is)
    tiphist(:,:,is)=piphiss(is)
    tidryr(:,:,is)=aintf%dryr(is)%vl
  end do
  tidryr(:,:,isaint+1)=aintf%dryr(aintf%tp(kintso4)%isce)%vr
  !
  !-----------------------------------------------------------------------
  !     * growth factor from r(t)=r(t=0)*c, with c=car1+car2*r(t=0),
  !     * for dry particle radius r and time t. it is assumed that
  !     * the relative increase in dry particle radius for each section
  !     * equals (vt/v)**(1/3), where v is the initial total volume for
  !     * h2so4 aerosol and vt is the volume after in-cloud production.
  !     * in other words, in-cloud chemical production of sulphate aerosol
  !     * is assumed to be proportional to the initial volume of
  !     * aerosol in the droplets (volume-controlled growth).
  !
  term4=1./3.
  if (isaint > 0) then
    term1=pismas
    where (2+abs(exponent(term1) - exponent(timass)) &
        < maxexponent(term1) .and. timass/=0. )
      term1=1.+term1/timass
      term1=min(max(term1,1._r8),ylarge8)
    else where
      term1=1.
    end where
    term2=term1
    !
    !       * the same as above for partially activated size section.
    !       * compute the ratio of mass change per current mass in
    !       * partly activated section (term6) using the change in mass
    !       * in that section (term5).
    !
    term3=term1
    term1=1.
    do l=1,leva
      do il=1,ilga
        isl=tiicrit(il,l)
        if (isl /= ina) then
          term5=(term3(il,l)-1.)*timassp(il,l)
          term6=timassa(il,l)
          if (2+abs(exponent(term5) - exponent(term6)) &
              < maxexponent(term5) .and. term6/=0. ) then
            term1(il,l)=1.+term5/term6
          end if
        end if
      end do
    end do
    term1=min(max(term1,1._r8),term3)
    term3=term1
    timast=0.
    timasso4=0.
    do l=1,leva
      do il=1,ilga
        isl=tiicrit(il,l)
        if (isl /= ina) then
          timast(il,l,isl)=pimas(il,l,isl)*max(term3(il,l),1._r8)
          timasso4(il,l,isl)=max(timast(il,l,isl)-pimas(il,l,isl),0.)
          do is=isl+1,isaint
            timast(il,l,is)=pimas(il,l,is)*max(term2(il,l),1._r8)
            timasso4(il,l,is)=max(timast(il,l,is)-pimas(il,l,is),0.)
          end do
        end if
      end do
    end do
    !
    !       * save results for mass growth factor.
    !
    tifrc=pifrc
    tifrc(:,:,:,kintso4)=tifrc(:,:,:,kintso4)+timasso4/pimas(:,:,:)
    ticar1=tifrc
    ticar2=0.0_r8
    !
    ! radius growth factor (all species).
    !
    ticar1t=0.0_r8
    ticar2t=0.0_r8
    do k=1,kint
      ticar1t(:,:,:) = ticar1t(:,:,:) + tifrc(:,:,:,k)
    end do
    ticar1t=ticar1t**(1./3.)
  end if
  !
  !-----------------------------------------------------------------------
  !     * particle growth due to condensation/evaporation. the following
  !     * calculations provide the updated size distributions for
  !     * particle number, sulphur aerosol mass, and mass of other
  !     * aerosol species after the condensation step.
  !
  dirsn=0.
  dirsm=0.
  pisclm=1.
  if (isaint > 0) then
    call pgrpar (tidp0l,tidp1l,tidp2l,tidp3l,tidp4l, &
                 tidp0r,tidp1r,tidp2r,tidp3r,tidp4r, &
                 tidp0s,tidp1s,tidp2s,tidp3s,tidp4s, &
                 tii0l,tii0r,ticar1t,ticar2t,pin0, &
                 tidryr,tiphist,tidphit,piphi0,pipsi,ilga,leva, &
                 isaint,ierr,imodc)
    call pgrwthn(tint,dirsn,tii0l,tii0r,tidp0l,tidp0r,tidp0s, &
                 pin0,ilga,leva,isaint)
    call pgrwthmv(timst,dirsm,dacnd,pifrc,tii0l,tii0r, &
                 tidp3l,tidp4l,tidp3r,tidp4r,tidp3s,tidp4s, &
                 ticar1,ticar2,pisclm,pin0,piddn,ilga,leva,isaint)
  end if
  !
  !-----------------------------------------------------------------------
  !     * number and mass fixers. this corrects for any truncation
  !     * errors that may have occurred previously. the approach is
  !     * to scale the total number and mass concentrations so that the
  !     * final total mass will be consistent with the corresponding
  !     * physico-chemical production and loss rates.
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
  pimtot=sum(tims,dim=3)
  pimtot(:,:,kintso4)=pimtot(:,:,kintso4)+pismas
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
       end if
     end do
  end do  
  do k=1,kint
    do l=1,leva
      do il=1,ilga
      !
      !       correct aerosol species mass concentration.
      !
        term6=pimtot(il,l,k)
        if (2+abs(exponent(term6) - exponent(totm(il,l,k))) &
            < maxexponent(term6) .and. totm(il,l,k)/=0. ) then
          cfm=term6/totm(il,l,k)
          timst(il,l,:,k)=timst(il,l,:,k)*cfm
        end if
      end do
    end do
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
end subroutine sicprd
