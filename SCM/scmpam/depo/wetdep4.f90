!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine wetdep4(ilg,il1,il2,ilev,pxtp10, &
                   pxtp1c,zmtof,zrho0,pmratep,zmlwc, &
                   pfsnow,pfrain,pdep3d,zclf,clrfr,phenry, &
                   clrfs,pfevap,pfsubl,pdclr,pdcld,jt,iso4)
  !
  !     *wetdep4* calculates the wet deposition of trace gases or aerosols
  !
  !     * feb 18/2009 - k.vonsalzen. new version for gcm15h:
  !     *                            - add diagnostics for in-cloud and
  !     *                              clear-sky sources and sinks of
  !     *                              tracers.
  !     * dec 16/07 -  k. vonsalzen. previous version wetdep3 for gcm15g:
  !     *                            - bugfixes for scavenging.
  !     * jun 20/06 -  m. lazare.    previous version wetdep2 for gcm15f:
  !     *                            - use variable instead of constant
  !     *                              in intrinsics such as "max",
  !     *                              so that can compile in 32-bit mode
  !     *                              with real(8).
  !
  !   purpose
  !  ---------
  !   to calculate the wet scavenging of gases or aerosols in clouds
  !
  !   interface
  !  -------------
  !   this routine is called from *xtchemie*
  !   c
  !  method
  !  -------
  !
  !   no externals
  !---------------
  !
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iso4
  integer, intent(in) :: jt
  !
  real, intent(in), dimension(ilg,ilev) :: zmlwc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: pxtp10 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: pxtp1c !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zmtof   !< Fall rate within model grid \f$[m/s]\f$
  real, intent(in), dimension(ilg,ilev) :: pmratep !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pfsnow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zrho0 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pfevap !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zclf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: clrfr !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pfrain !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: clrfs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pfsubl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: pdep3d !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: phenry !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: pdclr !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: pdcld !< Variable description\f$[units]\f$
  !
  integer :: il
  integer :: jk
  real :: zbcscav
  real :: zcolleff
  real :: zcons1
  real :: zep
  real :: zeps
  real :: zftom
  real :: zicscav
  real :: zmin
  real :: zzeff
  real, dimension(ilg) :: zdepr !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdeps !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: pdepr !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: pdeps !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  !
  real, parameter :: one = 1.
  real, parameter :: zero = 0.
  !====================================================================
  !     * physical constants
  !
  zcons1 = 5.2
  zcolleff = 0.1
  zmin = 1.e-20
  zep = 1.
  !
  pdeps = 0.
  pdepr = 0.
  pdclr = 0.
  pdcld = 0.
  do il = il1,il2
    zdepr(il) = 0.
    zdeps(il) = 0.
  end do ! loop 100
  !
  !     * major vertical loop.
  !
  do jk = 1,ilev
    do il = il1,il2
      pxtp1c(il,jk) = max(zero,pxtp1c(il,jk))
      pxtp10(il,jk) = max(zero,pxtp10(il,jk))
    end do ! loop 110
    !
    !   2. in-cloud scavenging (giorgi + chameides)
    !
    do il = il1,il2
      if (pmratep(il,jk) > zmin) then
        zicscav = pmratep(il,jk)/zmlwc(il,jk)
        zicscav = max(zero,min(one,zicscav))
        zeps = zep * phenry(il,jk)
        zicscav = zeps * zicscav
        !
        !           no scavenging in ice-clouds
        !
        pdepr(il,jk) = pdepr(il,jk) + pxtp1c(il,jk) * zicscav &
                       * zclf(il,jk)
        pdcld(il,jk) = pdcld(il,jk) + pxtp1c(il,jk) * zicscav
        !           pxtp1c(il,jk)=pxtp1c(il,jk)*(1.-zicscav)
      end if
    end do ! loop 120
    !
    !   3. below cloud scavenging for ice and water clouds.
    !
    do il = il1,il2
      if (pfsnow(il,jk) > zmin .and. clrfs(il,jk) >= 0.05) then
        zzeff = zcolleff * 3.
        zftom = 1./zmtof(il,jk)
        zbcscav = zcons1 * zzeff * (pfsnow(il,jk)/clrfs(il,jk)) &
                  * zftom * zrho0(il,jk)
        zbcscav = max(zero,min(one,zbcscav))
        pdeps(il,jk) = pdeps(il,jk) + zbcscav * pxtp10(il,jk) * &
                       clrfs(il,jk)
        if (zclf(il,jk) < 0.99) then
          pdclr(il,jk) = pdclr(il,jk) + zbcscav * pxtp10(il,jk) &
                         * clrfs(il,jk)/(1. - zclf(il,jk))
        end if
      end if
    end do ! loop 140
    do il = il1,il2
      if (pfrain(il,jk) > zmin .and. clrfr(il,jk) >= 0.05) then
        zzeff = zcolleff * 3.
        zftom = 1./zmtof(il,jk)
        zbcscav = zcons1 * zzeff * (pfrain(il,jk)/clrfr(il,jk)) &
                  * zftom * zrho0(il,jk)
        zbcscav = max(zero,min(one,zbcscav))
        pdepr(il,jk) = pdepr(il,jk) + zbcscav * pxtp10(il,jk) * &
                       clrfr(il,jk)
        if (zclf(il,jk) < 0.99) then
          pdclr(il,jk) = pdclr(il,jk) + zbcscav * pxtp10(il,jk) &
                         * clrfr(il,jk)/(1. - zclf(il,jk))
        end if
      end if
    end do ! loop 145
    do il = il1,il2
      zdepr(il) = zdepr(il) + pdepr(il,jk) * zmtof(il,jk)
      zdeps(il) = zdeps(il) + pdeps(il,jk) * zmtof(il,jk)
    end do
    !
    !   4. reevaporation. only complete evaporation of rrecip in the
    !      clear-sky portion of the grid cell that is affected by rain)
    !      will cause tracers to be released into the environment.
    !
    do il = il1,il2
      zftom = 1./zmtof(il,jk)
      pdeps(il,jk) = pdeps(il,jk) - zdeps(il) * zftom * pfsubl(il,jk)
      if (zclf(il,jk) < 0.99) then
        pdclr(il,jk) = pdclr(il,jk) &
                       - zdeps(il) * zftom * pfsubl(il,jk)/(1. - zclf(il,jk))
      end if
      zdeps(il) = zdeps(il) * (1. - pfsubl(il,jk))
    end do
    do il = il1,il2
      zftom = 1./zmtof(il,jk)
      pdepr(il,jk) = pdepr(il,jk) - zdepr(il) * zftom * pfevap(il,jk)
      if (zclf(il,jk) < 0.99) then
        pdclr(il,jk) = pdclr(il,jk) &
                       - zdepr(il) * zftom * pfevap(il,jk)/(1. - zclf(il,jk))
      end if
      zdepr(il) = zdepr(il) * (1. - pfevap(il,jk))
    end do
    do il = il1,il2
      pdep3d(il,jk) = pdep3d(il,jk) + pdepr(il,jk) + pdeps(il,jk)
      pdclr (il,jk) = min(pdclr(il,jk),pxtp10(il,jk))
      pdcld (il,jk) = min(pdcld(il,jk),pxtp1c(il,jk))
    end do
  end do ! loop 160
  !
  return
end subroutine wetdep4
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
