!> \file
!> \brief Removal of single or multiple aerosol species from size distribution.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
!
subroutine extacmp (pidndt,pidmdt,pidfdt,pifrc,piddn,pimas,pin0,pinum,piphi0,pipsi, &
                    kintrmv,dt,ilga,leva,dirsn,dirsm,ierr)
  !
  use sdparm, only : aintf,isaint,kint,pidphis,piphiss,ytiny,ina
  use fpdef,  only : r8
  !
  implicit none
  !
  integer, intent(in) :: ilga !< Number of grid points in the horizontal direction
  integer, intent(in) :: leva !< Number of grid points in the vertical direction
  real, intent(in) :: dt !< time step
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !< Number tendency \f$[1/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !< Mass tendency \f$[kg/kg/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !< Aerosol species mass fraction tendency
  !< \f$[1/sec]\f$, int. mixture
  real, intent(out), dimension(ilga,leva) :: dirsn !< Number residuum from numerical truncation in growth
  !< calculations \f$[kg/kg]\f$ int. mixture
  real, intent(out), dimension(ilga,leva,kint) :: dirsm !< Mass residuum from num. truncation in
  !< growth calculations \f$[kg/kg]\f$ int. mixture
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
  integer, intent(in), dimension(kint) :: kintrmv !< Tracer index of aerosol species to be removed
  integer, intent(out) :: ierr !< Warning code index
  !
  !     internal work variables
  !
  integer :: is !<
  integer :: isl !<
  integer :: ish !<
  integer :: il !<
  integer :: l !<
  integer :: k !<
  real :: cfn !<
  real :: cfm !<
  real :: term6 !<
  !
  !     numerical constants
  !
  integer, parameter :: imodc=2 !< growth model to be used
  logical, parameter :: krcycl=.true. !< switch fo re-inserting residual aerosol mass and number
                                      !< into the largest size section to ensure that the particles
                                      !< cannot outgrow the simulated size distribution range
  !
  !     * local fields
  !
  real, dimension(ilga,leva,isaint,kint) :: tims
  real(r8), dimension(ilga,leva,isaint,kint) :: timst
  real(r8), dimension(ilga,leva,isaint,kint) :: dacnd
  real, dimension(ilga,leva,kint) :: pimtot 
  real, dimension(ilga,leva,isaint) :: tint
  real, dimension(ilga,leva,isaint) :: timt
  real, dimension(ilga,leva,isaint,kint) :: tifrc
  real, dimension(ilga,leva,isaint,kint) :: ticarl
  real, dimension(ilga,leva,isaint,kint) :: ticarr
  real(r8), dimension(ilga,leva,isaint) :: ticar1t
  real(r8), dimension(ilga,leva,isaint) :: ticar2t
  real(r8), dimension(ilga,leva,isaint,kint) :: ticar1
  real(r8), dimension(ilga,leva,isaint,kint) :: ticar2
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
  real, dimension(ilga,leva,isaint+1) :: tidryrt 
  real, dimension(isaint+1) :: tidryr 
  real, dimension(ilga,leva,kint) :: picndm 
  real, dimension(ilga,leva,isaint,kint) :: pisclm
  real(r8), dimension(ilga,leva) :: term4
  real(r8), dimension(ilga,leva,kint) :: totm
  real(r8), dimension(ilga,leva) :: totn
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  ierr=0
  pidndt=0.
  pidmdt=0.
  pidfdt=0.
  !
  !     temporary aerosol concentrations and sizes, for internally mixed aerosol type.
  !
  do is=1,isaint
    do k=1,kint
      tims(:,:,is,k)=pimas(:,:,is) * pifrc(:,:,is,k)
    end do
    tidphit(:,:,is)=pidphis(is)
    tiphist(:,:,is)=piphiss(is)
    tidryr(is)=aintf%dryr(is)%vl
    tidryrt(:,:,is)=tidryr(is)
  end do
  tidryr(isaint+1)=aintf%dryr(isaint)%vr
  tidryrt(:,:,isaint+1)=tidryr(isaint+1)
  !
  !     total concentration of all aerosol species to be removed.
  !
  picndm = 0.
  do k=1,kint
    if ( kintrmv(k) .ne. ina ) then
      do is=1,isaint
        picndm(:,:,k) = picndm(:,:,k) -tims(:,:,is,k)
      enddo
    endif
  enddo
  !
  !     particle mass growth factor, from integration of c=r*dr over one time step,
  !     from time 0 to t, units: m**2. This follows from r(t)=r(t=0)+c/r(t=0),
  !     where c is approximated as a linear funtion of the particle radius r
  !     in each section i, c(i) = c1(i) + c2(i) * r(t=0). the new particle
  !     radius, after removal of an aerosol species is given by r+dr=r*(sum_fx)**(1/3),
  !     where sum_fx is the sum over all the mass fractions in the aerosol,
  !     after removal of the species. therefore, c can be expressed as
  !     c = r(t=0)**2 * (sum_fx**(1/3) - 1), assuming the density does not change.
  !
  tifrc = pifrc
  do k=1,kint
    if ( kintrmv(k) .ne. ina ) then
      tifrc(:,:,:,k)=0.
    endif
  enddo
  ticar1 = tifrc
  !
  ! radius growth factor (all species).
  !
  ticar2 = 0.0_r8
  ticar1t=0.0_r8
  ticar2t=0.0_r8
  do k=1,kint
    ticar1t(:,:,:) = ticar1t(:,:,:) + tifrc(:,:,:,k)
  end do
  ticar1t=ticar1t**(1./3.)
  !
  !-----------------------------------------------------------------------
  !     particle growth due to condensation/evaporation. the following
  !     calculations provide the updated size distributions for
  !     particle number, sulfur aerosol mass, and mass of other
  !     aerosol species after the condensation step.
  !
  pisclm=1.
  dirsn=0.
  dirsm=0.
  call pgrpar (tidp0l,tidp1l,tidp2l,tidp3l,tidp4l, &
               tidp0r,tidp1r,tidp2r,tidp3r,tidp4r, &
               tidp0s,tidp1s,tidp2s,tidp3s,tidp4s, &
               tii0l,tii0r,ticar1t,ticar2t,pin0, &
               tidryrt,tiphist,tidphit,piphi0,pipsi,ilga,leva, &
               isaint,ierr,imodc)
  call pgrwthn(tint,dirsn,tii0l,tii0r,tidp0l,tidp0r,tidp0s, &
               pin0,ilga,leva,isaint)
  call pgrwthmv(timst,dirsm,dacnd,pifrc,tii0l,tii0r, &
               tidp3l,tidp4l,tidp3r,tidp4r,tidp3s,tidp4s, &
               ticar1,ticar2,pisclm,pin0,piddn,ilga,leva,isaint)
  !
  !-----------------------------------------------------------------------
  !     number and mass fixers. this corrects for any truncation
  !     errors that may have occurred previously. the approach is
  !     to scale the total number and mass concentrations so that the
  !     final total mass will be consistent with the corresponding
  !     physico-chemical production and loss rates.
  !
  if ( krcycl ) then
    timst(:,:,isaint,:)=timst(:,:,isaint,:)+dirsm(:,:,:)
    tint(:,:,isaint)=tint(:,:,isaint)+dirsn(:,:)
  endif
  totm=sum(timst,dim=3)+dirsm
  totn=sum(tint ,dim=3)+dirsn
  pimtot=sum(tims ,dim=3)
  term4=sum(pinum,dim=3)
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
    if ( kintrmv(k) .ne. ina ) then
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
end subroutine extacmp
