!> \file
!> \brief Calculate PLA parameters for dust emission flux
!!
!! @author R. Digby, Y. Peng, K. von Salzen
!
subroutine dustflux2pla(fluxmas, fluxnum, dndt, dmdt,   &
                        phis0, dphi0, rad_low, rad_ctr, &
                        dpa, dtpam, ilga, leva,         &
                        int_or_ext, nasec, nsec)
  !
  !     * this routine calculates the surface dust emission flux
  !     * in accumulation and coarse modes
  !
  use duparm, only : nbins, pi,              &
                     imin_fine, imax_fine,   &
                     imin_coarse, imax_coarse

  use sdparm, only :  aextf, aintf, iexmd, iinmd, &
                      isaext, isaint, isextmd, isintmd, &
                      kextmd, kint, kintmd, yna, ytiny

  use sdphys, only : grav
  !
  implicit none
  !
  character(len=3), intent(in) :: int_or_ext
  !
  integer, intent(in) :: ilga  !< number of grid points in the horizontal direction
  integer, intent(in) :: leva  !< number of grid points in the vertical direction
  integer, intent(in) :: nasec !< number of size sections - all aerosols
  integer, intent(in) :: nsec  !< number of size sections - mineral dust
  !
  real, intent(in),  dimension(ilga,nbins)      :: fluxmas !< mass flux in 192 size bins [kg/m2/s]
  real, intent(in),  dimension(ilga,nbins)      :: fluxnum !< number flux in 192 size bins [1/m2/s]
  real, intent(in),  dimension(ilga,leva,nasec) :: phis0   !< dry particle size ln(Rp/R0) at section boundaries
  real, intent(in),  dimension(ilga,leva,nasec) :: dphi0   !< dry particle radius at section centres [m]
  real, intent(in),  dimension(nbins)           :: rad_low !< radius at lower edge of size bin [cm]
  real, intent(in),  dimension(nbins)           :: rad_ctr !< radius at centre of size bin [cm]
  real, intent(in),  dimension(ilga,leva)       :: dpa     !< pressure dif between bottom and top of grid cell [Pa]
  real, intent(in)                              :: dtpam   !< PAM internal time step [s]
  !
  real, intent(out), dimension(ilga,leva,nasec) :: dndt    !< number tendency [1/m2/s]
  real, intent(out), dimension(ilga,leva,nasec) :: dmdt    !< mass tendency [kg/m2/s]
  !
  !  internal work fields
  !
  !  reshaped arrays for pla2nm (hence the extra dimension)
  real, dimension(ilga,1,nsec) :: phi0   !<
  real, dimension(ilga,1,nsec) :: n0     !<
  real, dimension(ilga,1,nsec) :: psi    !<
  real, dimension(ilga,1,nsec) :: fnum   !<
  real, dimension(ilga,1,nsec) :: fmas   !<
  real, dimension(ilga,1,nsec) :: cnum   !<
  real, dimension(ilga,1,nsec) :: cmas   !<
  real, dimension(ilga,1,nsec) :: fdphi0 !<
  real, dimension(ilga,1,nsec) :: fphis0 !<
  real, dimension(ilga,1,nsec) :: fddn   !<
  !
  !  working values
  real, dimension(nsec)  :: sec_var !< variance for each section
  real :: sec_fluxnum !< total number flux in this section [particles/m2/s]
  real :: sec_wgt_rad !< number-weighted mean radius in this section [cm]
  real :: rad1 
  real :: rad2
  real :: denom
  !
  !  indices and iterators
  integer, dimension(nsec) :: istart
  integer, dimension(nsec) :: istop
  integer :: il 
  integer :: isec
  integer :: ibin

  !-----------------------------------------------------------------------
  !  Some basic setup
  !

  ! define indices of section edges
  if (nsec==1) then
    istart(1) = imin_fine
    istop(1)  = imax_coarse
  else if (nsec==2) then
    istart(1) = imin_fine
    istop(1)  = imax_fine
    istart(2) = imin_coarse
    istop(2)  = imax_coarse
  else
    write(6,*) 'unexpected nsec=',nsec
    call xit('dustflux2pla',-1)
  end if

  !  define section variance
  if (nsec==1) then
    sec_var(1) = 2.3
  else if (nsec==2) then
    sec_var(1) = 2.5
    sec_var(2) = 1.5
  end if

  !-----------------------------------------------------------------------
  !  Divide flux from 192 bins into appropriate number of sections
  !  Calculate n0, phi0, psi for these sections
  !

  do il = 1, ilga 
    do isec = 1, nsec

      ! initialize local values
      sec_fluxnum = 0.
      sec_wgt_rad = 0.
  
      ! calculate total number flux and number-weighted avg radius for this section
      do ibin = istart(isec), istop(isec)
        sec_fluxnum = sec_fluxnum + fluxnum(il,ibin) ! [1/m2/s]
        sec_wgt_rad = sec_wgt_rad + fluxnum(il,ibin) * rad_ctr(ibin)
      end do

      if (sec_fluxnum > 0.0) then
         sec_wgt_rad = sec_wgt_rad / sec_fluxnum * 1e4 ! convert to [um] for reasons I don't understand
                                                    ! but that's what the original scheme uses...
        
         ! use number flux in this section to calculate pla params
         rad1 = rad_low(istart(isec))  ! lower bound of this section [cm]
         rad2 = rad_low(istop(isec)+1) ! upper bound of this section [cm]
         denom = sqrt(2.*pi) * log(rad2/rad1) * log(sec_var(isec)) ! [dimensionless]
         n0  (il,1,isec) = sec_fluxnum / denom   ! [1/m2/s]
         phi0(il,1,isec) = log(sec_wgt_rad) ! officially log(R/R0) so ratio is dimensionless
         psi (il,1,isec) = 1./(2.*log(sec_var(isec))**2) ! [dimensionless]
      else
         n0  (il,1,isec) = 0.0
         phi0(il,1,isec) = yna
         psi (il,1,isec) = yna
      end if

    end do ! isec
  end do

  !-----------------------------------------------------------------------
  !  Use pla2nm to calculate mass and number concentrations
  !

  ! set values of other arrays to pass to pla2nm
  ! these are all prescribed values, see pam.F90
  if (int_or_ext=="ext") then 
    do isec = 1, nsec
      fphis0 (:,1,isec) = phis0(:,leva,iexmd(isec))
      fdphi0 (:,1,isec) = dphi0(:,leva,iexmd(isec))
      fddn   (:,1,isec) = aextf%tp(kextmd)%dens
    end do
  else if (int_or_ext=="int") then 
    do isec = 1, nsec
      fphis0 (:,1,isec) = phis0(:,leva,iinmd(isec))
      fdphi0 (:,1,isec) = dphi0(:,leva,iinmd(isec))
      fddn   (:,1,isec) = aintf%tp(kintmd)%dens
    end do
  end if
  
  ! call pla2nm on the completed arrays 
  call pla2nm(fnum, fmas, & !< output
              n0, phi0, psi, & !< calculated from fluxnum
              fphis0, fdphi0, fddn, ilga, 1, nsec) !< constants


  !-----------------------------------------------------------------------
  !  Calculate desired output fields
  !

  !  convert fluxes to change in concentrations in first model layer
  do isec = 1, nsec
    where (abs(fnum(:,1,isec)-yna) > ytiny .and. &
           abs(fmas(:,1,isec)-yna) > ytiny)
      cnum(:,1,isec) = fnum(:,1,isec) * grav * dtpam / dpa(:,leva)
      cmas(:,1,isec) = fmas(:,1,isec) * grav * dtpam / dpa(:,leva)
    else where
      cnum(:,1,isec) = 0.
      cmas(:,1,isec) = 0.
    end where
  end do
  
  ! calculate mass and number tendencies
  dndt(:,:,:) = 0.
  dmdt(:,:,:) = 0.
  do isec = 1, nsec
    if (int_or_ext=="ext") then 
      dndt(:,leva,iexmd(isec)) = cnum(:,1,isec) / dtpam
      dmdt(:,leva,iexmd(isec)) = cmas(:,1,isec) / dtpam
    else if (int_or_ext=="int") then 
      dndt(:,leva,iinmd(isec)) = cnum(:,1,isec) / dtpam
      dmdt(:,leva,iinmd(isec)) = cmas(:,1,isec) / dtpam
    end if
  end do

  !-----------------------------------------------------------------------
  ! 
  return 
end subroutine dustflux2pla
!> \file
