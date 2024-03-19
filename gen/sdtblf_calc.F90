module sdtblf_calc
  use sdparm, only : yna, ylarge, sqrtpi, ysmall, ytiny
  use sdcode, only : aerf, erfi
  
  implicit none
  
  private
  public :: presd
  
  contains
  
  subroutine presd(ntab)
    use sdtmp, only : tblt
!
!     * This routine generates data tables for phi and dphi as a function
!     * of psi and r for given size interval and number of bins.
!     * Two sets of tables are produced, the first one is for positive values
!     * of psi and the second one is for negative values of psi.
!
!     * Note that a doubling of idr will lead to a reduction in the rms-error
!     * for any given number size distribution by approx. a factor of 4
!     * without causing any noticeable additional computiational overhead
!     * in the PLA-model that uses these tables. thus, large values of idr 
!     * are recommended.

   implicit none
   
   integer, intent(in) :: ntab
   
! * Main parameters.

!
! * Numerical constants and array dimensions.
!
   integer, parameter :: idr = 500+1      ! Dimension of output array for rat
   integer, parameter :: idp = 40+1       ! Dimension of output array for psi
!
   real, parameter :: psimin = .1      ! minimum value of psi
   real, parameter :: psimax = 100.    ! maximum value of psi
   real, parameter :: fexp = 7.        ! for shape of psi-profile
!
   real, dimension(idp, idr) :: phip, phin, dphip, dphin
   real, dimension(idr) :: rat
   real, dimension(idp) :: psip, psin
   real :: ax, ay
   real :: aincr
   real :: dpstar
   real :: ythr1, ythr2
   integer :: ind
   integer :: ia
   integer :: icnt
   real, dimension(4), parameter :: dpstari = [1.61734342, 2.80000000, 4.85203026, 1.24986112]
!
! * Internal functions.
!
   real :: fx
   real :: xmin
   real :: xmax
   real :: wx
   real :: zx
   real :: zpsi
!
!----------------------------------------------------------------------
!  * Width of bins.
!
!  aphii=log(rb)
!  aphie=log(re)
!  dphit=aphie-aphii
!  dpstar=dphit/real(iszx)
   dpstar=3. * 7. * log(2.) / 3.
!
!  * Determine accuracy to prevent floating point over/underflow
!  * in calculations involving erf().
!
   aincr=0.05
   ax=0.
   ythr1=yna
   do ind=1,1000
     ax = ax+aincr
     ay = aerf(real(ax, kind = 8))
!     ay2 = erfc(ax)
     if (abs(ay-1.0) <= epsilon(ay) .and. abs(ythr1-yna) <= ytiny) then
       ythr1=ax-aincr
     end if
   end do
!
!  * determine accuracy to prevent floating point over/underflow
!  * in calculations involving erfi().the first check prevents
!  * floating point overflow in calculation of exp(arg**2) in erfi(),
!  * the second floating point overflow in applications of erfi().
!  * note that the first check is specific to the method that is used
!  * to numerically determine erfi().
!
   ax = 0.
   ythr2 = yna
   do ind = 1, 1000
     ax = ax + aincr
     if ( ax**2 >= 88.7228 .and. abs(ythr2-yna) <= ytiny) then
       ythr2 = ax-aincr
     end if
     ay = erfi(real(ax, kind=8))
     if (abs(ay)**2 >= huge(ay) .and. abs(ythr2-yna) <= ytiny) then
       ythr2 = ax-aincr
     end if
   end do
   
   fx = max(fexp, psimax / 20.)
   xmin = (exp(psimin / fx) - 1.) / (exp(psimin / fx) + 1.)
   xmax = (exp(psimax / fx) - 1.) / (exp(psimax / fx) + 1.)
   do ia = 1, idp
      wx = real(ia-1) / real(idp-1)
      zx = xmin * (1. - wx) + xmax * wx
      zpsi = log(((1. + zx) / (1. - zx))**fx)
!      psip(ia) = zpsi 
      call chop(psip(ia), zpsi)
   end do
   psin = -psip
!   
   do ind = 1, idr
      rat(ind) = real(ind - 1) / real(idr - 1)
   end do
   
   if (allocated(tblt)) deallocate(tblt)
   allocate(tblt(ntab))
   
   icnt = 1
   
   do while (icnt <= ntab)
   
      dpstar = dpstari(icnt)
      call cget(phip, dphip, psip, rat, dpstar, ythr1, ythr2, idp, idr)
      call cget(phin, dphin, psin, rat, dpstar, ythr1, ythr2, idp, idr)
   
      allocate(tblt(icnt)%phip(idp,idr))
      allocate(tblt(icnt)%dphip(idp,idr))
      allocate(tblt(icnt)%phin(idp,idr))
      allocate(tblt(icnt)%dphin(idp,idr))
      allocate(tblt(icnt)%psip(idp))
      allocate(tblt(icnt)%psin(idp))
      allocate(tblt(icnt)%rat(idr))
      
      !
      ! * copy calculated results into output arrays.
      !
      tblt(icnt)%idr     = idr
      tblt(icnt)%idp     = idp
      tblt(icnt)%idrm    = idr - 1
      tblt(icnt)%idpm    = idp - 1
      tblt(icnt)%dpstar0 = dpstar
      tblt(icnt)%yndef   = yna
      tblt(icnt)%phip    = phip
      tblt(icnt)%dphip   = dphip
      tblt(icnt)%phin    = phin
      tblt(icnt)%dphin   = dphin
      tblt(icnt)%psip    = psip
      tblt(icnt)%psin    = psin
      tblt(icnt)%rat     = rat
      
      icnt = icnt + 1
   end do

   return
  end subroutine presd
      
  subroutine cget(dphi, dphidr, psi, rat, dpstar, ythr1, ythr2, idp, idr)
!
   implicit none
   integer, intent(in) :: idp
   integer, intent(in) :: idr
   real, dimension(idp, idr), intent(out) :: dphi
   real, dimension(idp, idr), intent(out) :: dphidr
   real, dimension(idp), intent(in)  :: psi
   real, dimension(idr), intent(in)  :: rat
   real, intent(in)  :: dpstar
   real, intent(in)  :: ythr1
   real, intent(in)  :: ythr2
   
   integer :: ich
   integer :: icl
   integer :: icon
   integer :: ind
   integer :: ia
   real :: ratl
   real :: rath
   real :: psia
   real :: dphil
   real :: dphih
   real :: sdphi
   real :: srat
   
   do ind = 1,idr
      srat = rat(ind)
      do ia = 1, idp
!
!  * Values of dphi for given rat,psi.
!
         sdphi = yna
         psia = psi(ia)
         call getsd(sdphi, psia, srat, dpstar, ythr1, ythr2, icon)
!
!  * Derivative.
!
         dphidr(ia, ind) = yna
         if (icon /= 0) then
            ratl = max(srat - 1.e-03, 0.)
            rath = min(srat + 1.e-03, 1.)
            call getsd(dphil, psia, ratl, dpstar, ythr1, ythr2, icl)
            call getsd(dphih, psia, rath, dpstar, ythr1, ythr2, ich)
            if (icl /= 0 .and. ich /= 0) then
               dphidr(ia, ind) = (dphih - dphil) / (rath - ratl)
            else
               sdphi = yna
            end if
         end if
         dphi(ia, ind) = sdphi
      end do
   end do
!
   return
  end subroutine cget
   
  subroutine getsd(dphi, psi, rat, dpstar, ythr1, ythr2, icon)
!
   implicit none
!
   real, intent(out) :: dphi
   real, intent(in)  :: dpstar
   real, intent(in)  :: psi
   real, intent(in)  :: rat
   real, intent(in)  :: ythr1
   real, intent(in)  :: ythr2
   integer, intent(out) :: icon
   
   integer, parameter :: itmax = 1001
   integer :: iokay, iokay1, iokay2
   integer :: iokayo
   integer :: iit
   real :: af1, af2
   real :: adf1, adf2
   real :: adfun
   real :: afun
   real :: afuno
   real :: dphimax
   real :: dphimin
   real :: ddphi
   real :: dphis
   real :: sqtpsi
   real :: sigp
!
   sqtpsi = sqrt(abs(psi))
   sigp = sign(1., psi)
!
!  * Calculate critical function for a range of values of dphi
!  * to estimate approximate solution. this will serve as a
!  * starting point for newton-rhapson iterations of the critical
!  * function.
!
   dphimin = -25.
   dphimax = 25.
   ddphi = (dphimax - dphimin) / real(itmax-1)
   afun = yna
   iokay = -9
   dphis = 0.
   do iit = 1, itmax
      dphi = dphimin + ddphi * real(iit-1)
      afuno = afun
      iokayo = iokay
      call getf(afun, adfun, rat, psi, dphi, dpstar, sqtpsi, &
                sigp, ythr1, ythr2, iokay)
      if (iit > 1 .and. afun*afuno <= 0. .and. iokay /= 0 .and. &
          iokayo /= 0) dphis=dphi
   end do
! 
!  * Calculate dphi and its derivative for given (rat,psi) using 
!  * newton-rhapson method. if the method converges and if
!  * the error functions can be evaluated, icon=1, and the
!  * result for dphi is returned.
!
   icon = 0
   iokay = 1
   if (psi /= 0.) then
      dphi = dphis
      loop1: do iit = 1, itmax
         if (iokay /= 0) then
            call getf(afun, adfun, rat, psi, dphi, dpstar, sqtpsi, &
                      sigp, ythr1, ythr2, iokay)
            call getf(af1, adf1, rat, psi, dphi+ysmall, dpstar, sqtpsi, &
                      sigp, ythr1, ythr2, iokay1)
            call getf(af2, adf2, rat, psi, dphi-ysmall, dpstar, sqtpsi, &
                      sigp, ythr1, ythr2, iokay2)
            if (iokay /= 0 .and. iokay1 /= 0 .and. iokay2 /= 0 .and. & 
                af1*af2 <= 0.) then
               icon=iit
               exit loop1 
            end if
            if (iokay /= 0 .and. afun /= 0. .and. adfun /= 0.) then
               dphi = dphi - afun / adfun
            end if
         end if
      end do loop1
   end if
   if (icon /= 0) then
      dphi=yna
   end if

   return
  end subroutine getsd
   
  subroutine getf(afun, adfun, rat, psi, dphi, dpstar, sqtpsi, &
                   sigp, ythr1, ythr2, iokay)
!
   implicit none
   
   real, intent(out) :: afun
   real, intent(out) :: adfun
   real, intent(in)  :: dphi
   real, intent(in)  :: dpstar
   real, intent(in)  :: psi
   real, intent(in)  :: rat
   real, intent(in)  :: sqtpsi
   real, intent(in)  :: sigp
   real, intent(in)  :: ythr1
   real, intent(in)  :: ythr2
   integer, intent(out) :: iokay
   
   integer, parameter :: itmax = 1001
   integer :: iokay1, iokay2
   integer :: iokayo
   integer :: iit
   real :: arg1, arg2, arg3, arg4
   real :: aerf1, aerf2, aerf3, aerf4
   real :: aderf1, aderf2, aderf3, aderf4
   real :: asqmax, asqmin
   real :: asqmax1, asqmin1
   real :: asqmax2, asqmin2
   real :: aterm1, aterm2
!
!  * Calculate possible range for sqrt(abs(psi)) so that
!  * the error function calls do not cause any floating point
!  * errors.
!
   call chkb(asqmax1, asqmin1, psi, dphi, dpstar, sqtpsi, ythr1, ythr2)
   call chkb(asqmax2, asqmin2, psi, dphi,     0., sqtpsi, ythr1, ythr2)
   asqmin = min(asqmin1, asqmin2)
   asqmax = max(asqmax1, asqmax2)
!
!  * Calculate ciritical function and derivative.
!
   afun = yna
   adfun = yna
   iokay = 0
   if (sqtpsi >= asqmin .and. sqtpsi <= asqmax) then
      iokay=1
      arg1 = sqtpsi * (dpstar-dphi) - sigp*3. / (2.*sqtpsi)
      arg2 = -sqtpsi * dphi-sigp*3. / (2.*sqtpsi)
      arg3 = sqtpsi * (dpstar-dphi)
      arg4 = -sqtpsi * dphi
      if (psi > 0.) then
         aerf1 = aerf(real(arg1, kind = 8))
         aerf2 = aerf(real(arg2, kind = 8))
         aerf3 = aerf(real(arg3, kind = 8))
         aerf4 = aerf(real(arg4, kind = 8))
      else
         aerf1 = erfi(real(arg1, kind = 8))
         aerf2 = erfi(real(arg2, kind = 8))
         aerf3 = erfi(real(arg3, kind = 8))
         aerf4 = erfi(real(arg4, kind = 8))
      endif
!
!     * critical function.
!
      aterm1 = exp(3. * (rat * dpstar - dphi) - 9. / (4. * psi))
      aterm2 = (aerf1 - aerf2) / (aerf3 - aerf4)
      afun = aterm1 - aterm2
!
!     * derivative.
!
      aderf1 = -2. * exp(-sigp * arg1**2) * sqtpsi / sqrtpi
      aderf2 = -2. * exp(-sigp * arg2**2) * sqtpsi / sqrtpi
      aderf3 = -2. * exp(-sigp * arg3**2) * sqtpsi / sqrtpi
      aderf4 = -2. * exp(-sigp * arg4**2) * sqtpsi / sqrtpi
      adfun = -3. * aterm1  - ((aderf1 - aderf2) * (aerf3 - aerf4) - &
                 (aderf3 - aderf4) * (aerf1 - aerf2)) / (aerf3 - aerf4)**2
   end if
!
   return
  end subroutine getf
   
  subroutine chkb(asqmax, asqmin, psi, dphi, dpstar, sqtpsi, ythr1, ythr2)
!
   implicit none
   
   real, intent(out) :: asqmax
   real, intent(out) :: asqmin
   real, intent(in)  :: dphi
   real, intent(in)  :: dpstar
   real, intent(in)  :: psi
   real, intent(in)  :: sqtpsi
   real, intent(in)  :: ythr1
   real, intent(in)  :: ythr2
!
   real :: ythres
   real :: ythcrit

   ythres = merge(ythr1, ythr2, psi >= 0.)
   if (dpstar == dphi) then
      asqmin = max(3. / (2.*ythres), sqtpsi)
      asqmax = ylarge
   else
     if (psi >= 0.) then
        if (dpstar < dphi) then
           ythcrit = -3.*sqrt(-2.*(dpstar-dphi) / 3.)
           if (-ythres <= ythcrit) then
              asqmax = (-ythres-sqrt(ythres**2+6. * &
                       (dpstar-dphi))) / (2.*(dpstar-dphi))                
              asqmin = (-ythres+sqrt(ythres**2+6. * &
                       (dpstar-dphi))) / (2.*(dpstar-dphi))                
           else
              asqmax = -abs(yna)
              asqmin = abs(yna)
           end if
        else
           asqmax = ythres/(dpstar-dphi)
           asqmin = (-ythres+sqrt(ythres**2+6. * (dpstar-dphi))) / &
                    (2.*(dpstar-dphi))                
        end if
     else
        if (dpstar > dphi) then
           ythcrit = 3.*sqrt(2.*(dpstar-dphi) / 3.)
           if (ythres >= ythcrit) then
              asqmax = (ythres+sqrt(ythres**2-6.*(dpstar-dphi))) / &
                       (2.*(dpstar-dphi))                
              asqmin = (ythres-sqrt(ythres**2-6.*(dpstar-dphi))) / &
                       (2.*(dpstar-dphi))                
           else
              asqmax = -abs(yna)
              asqmin = abs(yna)
           end if
        else
           asqmax = -ythres/(dpstar-dphi)
           asqmin = (ythres-sqrt(ythres**2-6. * (dpstar-dphi))) / &
                    (2.*(dpstar-dphi))                
        end if
     end if
   end if
!
   return
  end subroutine chkb
   
  subroutine chop(aout, ain)

   implicit none
   real, intent(in)  :: ain
   real, intent(out) :: aout
!
   character(len=8) :: cform
   
   write(cform, '(e8.2)') ain
   read(cform, '(e8.2)') aout

   return
  end subroutine chop
  
 end module sdtblf_calc
