!> \file
!> \brief Initialize soil fields for dust emission
!!
!! @authors R. Digby, Y. Peng, and M. Lazare
!
!-----------------------------------------------------------------------
subroutine duinit(uth,mrel,mcum,srel)
  !
  use duparm, only : nbins, nsoils, nmodes, solspe,  &
                     dmin, dstep, d_thrsld, cuscpla, &
                     a_rnolds, b_rnolds, x_rnolds,   &
                     rhoa, rhop, pi
  use sdparm,  only : ytiny
  use sdphys, only : grav

  implicit none
  
  !
  !      * i/o fields
  !
  real, intent(out), dimension(nbins) :: uth   !< threshold friction vel for a dry surface
  real, intent(out), dimension(nsoils,nbins) :: mrel   !< relative mass distribution
  real, intent(out), dimension(nsoils,nbins) :: mcum   !< cumulative mass distribution
  real, intent(out), dimension(nsoils,nbins) :: srel   !< relative surface distribution
  !
  !      * internal work fields.
  !
  real :: diam      !< particle diameter (for integrating over particle size) 

  real :: B         !< working val in calculation of uth
  real :: fac1a     !< working val in calculation of uth
  real :: fac1b     !< working val in calculation of uth
  real :: fac1      !< working val in calculation of uth
  real :: denom     !< working val in calculation of uth
  real :: expon     !< working val in calculation of uth

  real :: dmed      !< working val in calculation of mrel,srel
  real :: sig       !< working val in calculation of mrel,srel
  real :: frac      !< working val in calculation of mrel,srel
  real :: term1     !< working val in calculation of mrel,srel
  real :: term2     !< working val in calculation of mrel,srel
  real :: term3     !< working val in calculation of mrel,srel
  real :: dM        !< working val in calculation of mrel,srel
  real :: dS_denom  !< working val in calculation of mrel,srel
  real :: mtotal    !< working val in calculation of mrel,srel
  real :: stotal    !< working val in calculation of mrel,srel

  integer :: ibin   !< for iteration over nbins
  integer :: isoil  !< for iteration over nsoils
  integer :: imode  !< for iteration over nmodes


  !--------------------------------------------------------------------
  !
  !  Calculate threshold friction velocity uth 
  !
  !  Here, calculate uth for a smooth dry surface as a function of
  !  particle diameter [M1995 eqn 5-7 / M1997 eqn 1-2]. 
  !  In the main emission script we will apply scale factors to 
  !  account for surface roughness and soil moisture.
  !
  !  Since we're integrating over particle diameter anyway, take the 
  !  opportunity to store the particle diameter for each size bin.
  !  

  diam = dmin 
  uth(:) = 0.

  do ibin = 1,nbins ! After 192 steps we have diam~0.011cm (desired dmax)

    B = a_rnolds * (diam ** x_rnolds) + b_rnolds
    fac1a = sqrt(rhop * (grav*100.) * diam / rhoa) ! grav is in SI units
    fac1b = sqrt(1. + d_thrsld /(diam ** 2.5))
    fac1 = 0.129 * fac1a * fac1b

    if (B < 10.) then 
      denom = sqrt(1.928 * (B ** 0.092) - 1.)
      uth(ibin) =  fac1 / denom
    else
      expon = - 0.0617 * (B - 10.)
      uth(ibin) = fac1 *  (1. - 0.0858 * exp(expon))
    end if

    diam = diam * exp(dstep)

  end do 

  ! scale uth by cuscale
  uth(:) = uth(:) * cuscpla 
  
  !
  ! Done calculation of uth (dims: nbins)
  !--------------------------------------------------------------------

  !--------------------------------------------------------------------
  !
  !  For each soil type, calculate the mass distribution and "relative 
  !  surface" ie the fraction of the surface that emits particles of 
  !  a given size [M1995 eqn 29-32].
  !

  ! The variables are called mrel and srel where rel = "relative"
  ! but they won't actually become relative distributions until the 
  ! final step where they are divided by mtot and stot respectively.

  mrel(:,:) = 0.
  srel(:,:) = 0.

  do isoil = 1,nsoils 

    ! go through soil components (coarse/fine sand, silt, clay)
    do imode = 1,nmodes

      ! read in properties for this component
      dmed = solspe((imode-1)*3+1,isoil)  ! median diameter of this component
      sig  = solspe((imode-1)*3+2,isoil)  ! standard deviation of this component
      frac = solspe((imode-1)*3+3,isoil)  ! fractional contribution of this component

      ! pre-calculate some terms for Marticorena 1995 eqn 29
      term1 = frac / (sqrt(2.*pi)*log(sig)) 
      term2 = -2.*(log(sig))**2.

      ! iterate over particle sizes
      diam = dmin
      do ibin = 1,nbins 

        ! calc terms for Marticorena 1995 eqn 29: dM(Dp) / dln(Dp) = sum(...)
        term3 = (log(diam)-log(dmed))**2.
        dM = term1 * exp(term3/term2) ! the "..." in sum(...)
        if (dM<=10.*ytiny) dM=0.

        ! calc denom for Marticorena 1995 eqn 30: dS(Dp) = dM(Dp)/(...)
        dS_denom = (2./3.) * rhop * diam  

        ! add to integral for this soil component (within this Dp step)
        mrel(isoil,ibin) = mrel(isoil,ibin) + dM*dstep 
        srel(isoil,ibin) = srel(isoil,ibin) + (dM/dS_denom)*dstep 

        ! prepare for next step
        diam = diam * exp(dstep)

      end do  ! finished integrating over particle size for this soil component
    end do  ! finished iterating over soil components (coarse/fine sand, silt, clay) for this soil type

    ! For this soil type, calculate mtotal and stotal and use them 
    ! to make mrel and srel "relative" as implied by the variable name

    mtotal = sum(mrel(isoil,:))
    stotal = sum(srel(isoil,:))

    mrel(isoil,:) = mrel(isoil,:) / mtotal
    srel(isoil,:) = srel(isoil,:) / stotal

    ! calculate cumulative mass distribution
    mcum(isoil,1) = mrel(isoil,1)
    do ibin = 2,nbins
      mcum(isoil,ibin) = mcum(isoil,ibin-1)+mrel(isoil,ibin)
    end do
    
  end do ! finished calculating mrel, srel for this soil type

  !--------------------------------------------------------------------

end subroutine duinit
