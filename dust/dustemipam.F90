!> \file
!> \brief Coordinates calculation of dust emission flux.
!!
!! @author R. Digby, Y. Peng, K. von Salzen
!
subroutine dustemipam(pedndt, pedmdt, pidfdt, pidndt, pidmdt, pimas,    &
                      pedphi0, pephis0, pidphi0, piphis0, pifrc,        &
                      dmsk, defa, defc, defz,                           &
                      ustarbs, zspdsbs, flnd, barefrac, gt, smfrac, fn, &
                      suz0, spot, st01, st02, st03, st04,       &
                      st06, st13, st14, st15, st16, st17,       &
                      dpa, dtpam, ilga, leva)
  !
  !     * this routine calculates the surface dust emission flux
  !     * in accumulation and coarse modes, the
  !
  use duparm, only : nsoils, nbins, dmin, dstep, rhop, pi, &
                     imin_fine, imax_fine, imin_coarse, imax_coarse

  use sdparm, only :  aextf, aintf, iexmd, iinmd, &
                      isaext, isaint, isextmd, isintmd, &
                      kextmd, kint, kintmd, yna, ytiny

  use sdphys, only : grav
  !
  implicit none
  !
  integer, intent(in) :: ilga  !< number of grid points in the horizontal direction
  integer, intent(in) :: leva  !< number of grid points in the vertical direction
  !
  real, intent(in) :: dtpam !< PAM internal time step [s]
  real, intent(in),  dimension(ilga,leva) :: dpa !< Difference in air pressure between bottom and top of grid cell [Pa]
  !
  real, intent(out), dimension(ilga,leva,isaext) :: pedndt !< number tendency, externally mixed [1/kg/s]
  real, intent(out), dimension(ilga,leva,isaext) :: pedmdt !< mass tendency, externally mixed [kg/kg/s]
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !< number tendency, internally mixed [1/kg/s]
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !< mass tendency, internally mixed [1/kg/sec]
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !< int mix species mass fraction tendency [1/s]
  !
  real, intent(out), dimension(ilga) :: dmsk !< dust emission mask: is this gridcell a potential source? [dimensionless]
  real, intent(out), dimension(ilga) :: defa !< dust emission flux, fine mode [kg/m2/s]
  real, intent(out), dimension(ilga) :: defc !< dust emission flux, coarse mode [kg/m2/s]
  real, intent(out), dimension(ilga) :: defz !< dust emission flux, xtracoarse mode (not included in vert flux) [kg/m2/s]
  !
  real, intent(in),  dimension(ilga,leva,isaext) :: pedphi0 !< dry particle radius in the centres of the size sections for externally mixed aerosol [m]
  real, intent(in),  dimension(ilga,leva,isaext) :: pephis0 !< dry particle size ln(Rp/R0) at the boundaries of the size sections for externally mixed aerosol [dimensionless]
  real, intent(in),  dimension(ilga,leva,isaint) :: pidphi0 !< dry particle radius in the centres of the size sections for internally mixed aerosol [m]
  real, intent(in),  dimension(ilga,leva,isaint) :: piphis0 !< dry particle size ln(Rp/R0) at the boundaries of the size sections for internally mixed aerosol [dimensionless]
  real, intent(in),  dimension(ilga,leva,isaint) :: pimas   !< dry mass concentration for internally mixed aerosol [kg/kg]
  real, intent(in),  dimension(ilga,leva,isaint,kint) :: pifrc !< mass fraction of each aerosol type for internally mixed aerosol
  !
  real, intent(in), dimension(ilga) :: ustarbs   !< wind friction velocity [m/s]
  real, intent(in), dimension(ilga) :: zspdsbs   !< surface wind speed including gustiness enhancement [m/s]
  real, intent(in), dimension(ilga) :: flnd      !< land fraction [dimensionless]
  real, intent(in), dimension(ilga) :: barefrac  !< bare bare soil fraction [dimensionless]
  real, intent(in), dimension(ilga) :: gt        !< instantaneous ground temperature [K]  
  real, intent(in), dimension(ilga) :: smfrac    !< soil moisture [???]
  real, intent(in), dimension(ilga) :: fn        !< snow cover [???]
  ! 
  real, intent(in), dimension(ilga) :: suz0 !< climatological surface roughness length [cm]
  real, intent(in), dimension(ilga) :: spot !< fraction of paleo lake bed soils in gridcell [dimensionless] 
  real, intent(in), dimension(ilga) :: st01 !< fraction of soil type 1 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st02 !< fraction of soil type 2 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st03 !< fraction of soil type 3 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st04 !< fraction of soil type 4 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st06 !< fraction of soil type 6 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st13 !< fraction of soil type 13 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st14 !< fraction of soil type 14 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st15 !< fraction of soil type 15 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st16 !< fraction of soil type 16 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st17 !< fraction of soil type 17 in gridcell [dimensionless]
  ! 
  !  internal work fields
  !
  real, dimension(nbins) :: uth !< threshold wind friction vel for a smooth dry surface [cm/s]
  real, dimension(nsoils,nbins) :: mrel !< mass distribution of each soil type [dimensionless]
  real, dimension(nsoils,nbins) :: mcum !< cumulative mass distribution of each soil type [dimensionless]
  real, dimension(nsoils,nbins) :: srel !< "relative surface" distribution of each soil type [dimensionless]
  !
  real, dimension(ilga,isintmd) :: cimast !<
  real, dimension(ilga,1,isextmd) :: fephi0 !<
  real, dimension(ilga,1,isextmd) :: fen0 !<
  real, dimension(ilga,1,isextmd) :: fepsi !<
  real, dimension(ilga,1,isextmd) :: feddn !<
  real, dimension(ilga,1,isextmd) :: fenum !<
  real, dimension(ilga,1,isextmd) :: femas !<
  real, dimension(ilga,1,isextmd) :: cenum !<
  real, dimension(ilga,1,isextmd) :: cemas !<
  real, dimension(ilga,1,isintmd) :: fiphi0 !<
  real, dimension(ilga,1,isintmd) :: fin0 !<
  real, dimension(ilga,1,isintmd) :: fipsi !<
  real, dimension(ilga,1,isintmd) :: fiddn !<
  real, dimension(ilga,1,isintmd) :: finum !<
  real, dimension(ilga,1,isintmd) :: fimas !<
  real, dimension(ilga,1,isintmd) :: cinum !<
  real, dimension(ilga,1,isintmd) :: cimas !<
  real, dimension(ilga,isaint,kint) :: cimaf !<
  !
  real, dimension(ilga,nbins) :: fluxmas !< size-resolved dust mass flux [kg/m2/s]
  real, dimension(ilga,nbins) :: fluxnum !< size-resolved dust number flux [num/m2/s]
  real, dimension(nbins) :: rad_low !< radius at lower edge of size bin [cm]
  real, dimension(nbins) :: rad_ctr !< radius at centre of size bin [cm]
  real :: diam      !< working val in various calculations (particle diameter)
  real :: newdiam   !< working val in various calculations (particle diameter)
  real :: denom     !< working val in various calculations (denominator)
  real :: fac       !< working val in various calculations (factor)
  !
  integer :: il
  integer :: isec
  integer :: ibin
  ! 
  character (len=3) :: int_or_ext ! flag: are we doing calculations for int or ext mixed?
  !
  !  call duinit: calculate inputs for dust emission
  !  only needs to be done once/run but is alas done every timestep
  !
  
  call duinit(uth, mrel, mcum, srel)

  !
  !  call dustflux: calculate emission flux per gridcell 
  !  in 192 size bins. "fluxmas" is called "fluxdist" in 
  !  dustflux.F90 but here renamed to emphasize that it is 
  !  the mass flux, as opposed to the number flux which we 
  !  will calculate next.
  !  Note that dustflux() scales by barefrac but not flnd.
  !  We will apply flnd after calculating PLA parameters.
  !
  call dustflux(fluxmas, uth, mrel, mcum, srel, dmsk,             & 
                ustarbs, zspdsbs, flnd, barefrac, gt, smfrac, fn, &
                suz0, spot, st01, st02, st03, st04,      &
                st06, st13, st14, st15, st16, st17,      &
                ilga)
    
  !
  !  use mass flux to calculate number flux
  !  fluxmas, rad, and rho are all in cgs 
  !  first define some handy particle radius arrays, then do main calc.
  ! 
  diam = dmin
  do ibin = 1, nbins
    newdiam = diam * exp(dstep)
    rad_low(ibin) = diam/2. ! radius at lower edge of bin [cm]
    rad_ctr(ibin) = (diam + newdiam)/4. ! radius at centre of bin [cm]
    diam = newdiam
  end do
  do il = 1, ilga
    do ibin = 1, nbins 
      denom = 4./3. * pi * rad_ctr(ibin)**3. * rhop ! mass per particle [g]
      fluxnum(il,ibin) = fluxmas(il,ibin) / denom ! [g/cm2/s] / [g/particle] = num/cm2/s
      diam = newdiam
    end do 
  end do


  ! 
  !  Convert fluxmas and fluxnum to SI 
  !
  fluxmas(:,:) = fluxmas(:,:) * 10.  ! g/cm2/s to kg/m2/s
  fluxnum(:,:) = fluxnum(:,:) * 1e4  ! num/cm2/s to num/m2/s

  !
  !  Express flux in terms of PLA params for lognormal distribution. 
  !  We may have externally and/or internally mixed dust, 
  !  each of which may have one or two size sections.
  !

  ! first for externally mixed dust 
  if (kextmd>0) then 
    int_or_ext = "ext"
    call dustflux2pla(fluxmas, fluxnum, pedndt, pedmdt,    &
                      pephis0, pedphi0, rad_low, rad_ctr,  &
                      dpa, dtpam, ilga, leva,              &
                      int_or_ext, isaext, isextmd)
    ! now we scale by flnd
    do il=1,ilga
      pedndt(il,:,:) = pedndt(il,:,:) * flnd(il)
      pedmdt(il,:,:) = pedmdt(il,:,:) * flnd(il)
    end do
  end if 

  ! then for internally mixed dust 
  if (kintmd>0) then 
    int_or_ext = "int"
    call dustflux2pla(fluxmas, fluxnum, pidndt, pidmdt,    &
                      piphis0, pidphi0, rad_low, rad_ctr,  &
                      dpa, dtpam, ilga, leva,              &
                      int_or_ext, isaint, isintmd)
    ! now we scale by flnd 
    do il=1,ilga
      pidndt(il,:,:) = pidndt(il,:,:) * flnd(il)
      pidmdt(il,:,:) = pidmdt(il,:,:) * flnd(il)
    end do
  end if 

  ! for internally mixed dust only, we also need to update 
  ! mass fraction of internally mixed aerosol
  if (kint > 0) then
    cimaf = pifrc(:,leva,:,:)
  end if

  if (kintmd > 0) then
    do isec = 1, isintmd

      ! adjust total-aerosol concentraion to include new dust
      cimast(:,isec) = pimas(:,leva,iinmd(isec)) + cimas(:,1,isec)
      
      ! calculate dust fraction of internally mixed aerosol
      ! note the flnd factor here too
      do il=1,ilga
        if (cimast(il,isec) > ytiny) then
          cimaf(il,iinmd(isec),:) = cimaf(il,iinmd(isec),:) &
                                  * pimas(il,leva,iinmd(isec)) / cimast(il,isec)
          cimaf(il,iinmd(isec),kintmd) = cimaf(il,iinmd(isec),kintmd) &
                                       + flnd(il) * cimas(il,1,isec) / cimast(il,isec)
        else
          cimaf(il,iinmd(isec),:) = pifrc(il,leva,iinmd(isec),:)
        end if
      end do ! il
    end do ! isec
  end if ! kintmd>0

  pidfdt(:,:,:,:) = 0.
  if (kint > 0) then
    pidfdt(:,leva,:,:) = (cimaf - pifrc(:,leva,:,:)) / dtpam
  end if

  !
  !  some diagnostics - these aren't actually written out right now
  !  (I think the appropriate deck was moved to diag4/old/)
  !  but at least I can print out the values.
  !
  do il = 1, ilga
    defa(il) = sum(fluxmas(il, imin_fine : imax_fine))
    defc(il) = sum(fluxmas(il, imin_coarse : imax_coarse))
    defz(il) = sum(fluxmas(il, imax_coarse : nbins))
  end do 

  ! 
  !-----------------------------------------------------------------------
  ! 
  return
end subroutine dustemipam

!> \file
