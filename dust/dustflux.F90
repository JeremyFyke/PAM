!> \file
!> \brief This routine calculates the surface dust emission flux
!>         in 192 size bins, which can then be lumped into bulk 
!>         or PLA sections as appropriate in other routines. 
!>         All calculations are in cgs.
!>         Note that this routine scales dust emissions by the bare 
!>         (non-vegetated) fraction, but *not* by the land fraction. 
!>         Instead the land fraction is applied in dustemibulk and  
!>         dustemipam, which call this routine. (The sequence in which
!>         scale factors are applied matters for PAM though not bulk.)
!>
!> @authors R. Digby, Y. Peng, K. von Salzen
!
!-----------------------------------------------------------------------
subroutine dustflux(fluxdist, uth, mrel, mcum, srel, dust_mask,     &
                    ustarbs, zspdsbs, flnd, barefrac, gt, smfr, fn, &
                    suz0, spot, st01, st02, st03, st04,             &
                    st06, st13, st14, st15, st16, st17,             &
                    ilga)

  use duparm, only : nsoils, nbins, nmodes, solspe, &
                     z0s, x12, w0, dmin, dstep, rhoa, rhop

  use sdphys, only : grav

  !
  implicit none
  !
  integer, intent(in) :: ilga      !< Number of grid points in the horizontal direction
  !
  !      * i/o fields.
  !
  real, intent(in), dimension(nbins)        :: uth  !< (from duinit) threshold wind friction vel for a smooth dry surface [cm/s]
  real, intent(in), dimension(nsoils,nbins) :: mrel !< (from duinit) mass distribution of each soil type [dimensionless]
  real, intent(in), dimension(nsoils,nbins) :: mcum !< (from duinit) cumulative mass distribution of each soil type [dimensionless]
  real, intent(in), dimension(nsoils,nbins) :: srel !< (from duinit) "relative surface" distribution of each soil type [dimensionless]
  ! 
  real, intent(in), dimension(ilga) :: ustarbs  !< wind friction velocity [m/s]
  real, intent(in), dimension(ilga) :: zspdsbs  !< surface wind speed including gustiness enhancement [m/s]
  real, intent(in), dimension(ilga) :: flnd     !< land fraction [dimensionless]
  real, intent(in), dimension(ilga) :: barefrac !< bare bare soil fraction [dimensionless]
  real, intent(in), dimension(ilga) :: gt       !< instantaneous ground temperature [K]  
  real, intent(in), dimension(ilga) :: smfr     !< soil moisture fraction [dimensionless]
  real, intent(in), dimension(ilga) :: fn       !< snow fraction [dimensionless]
  !   
  real, intent(in), dimension(ilga) :: suz0 !< climatological surface roughness length [cm]
  real, intent(in), dimension(ilga) :: spot !< fraction of paleo lake bed soils in gridcell [dimensionless] 
  real, intent(in), dimension(ilga) :: st01 !< fraction of soil type  1 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st02 !< fraction of soil type  2 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st03 !< fraction of soil type  3 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st04 !< fraction of soil type  4 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st06 !< fraction of soil type  6 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st13 !< fraction of soil type 13 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st14 !< fraction of soil type 14 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st15 !< fraction of soil type 15 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st16 !< fraction of soil type 16 in gridcell [dimensionless]
  real, intent(in), dimension(ilga) :: st17 !< fraction of soil type 17 in gridcell [dimensionless]
  !
  real, intent(out), dimension(ilga,nbins) :: fluxdist  !< dust emission flux, resolved into 192 size bins [g/cm2/s]
  real, intent(out), dimension(ilga)       :: dust_mask !< is this gridcell a potential dust source? (becomes DMSK)
  !
  !      * internal work fields
  !
  integer, dimension(nsoils)  :: calc_soil_flux   !< are we calculating flux for this soil type?
  !
  real, dimension(ilga)        :: ustar           !< wind friction velocity converted to cgs [cm/s] 
  real, dimension(nsoils)      :: thresh_moist    !< soil moisture threshold for each soil type
  real, dimension(ilga)        :: actual_moist    !< soil moisture in each grid cell
  real, dimension(nsoils,ilga) :: uth_scale_moist !< soil moisture correction applied to uth
  real, dimension(ilga)        :: uth_scale_drag  !< drag correction applied to uth 
  !
  real, dimension(ilga,nsoils,nbins) :: fluxdist_by_soiltype !< horizontal flux distribution per gridcell from each soil type [g/cm2/s]
  !
  real :: z01       !< roughness length 1 (here, = suz0(il) but ideally !=z02)
  real :: z02       !< roughness length 2 (here, = suz0(il) but ideally !=z01)
  real :: percent_clay !< working val in calculating of moisture correction
  real :: feff1     !< working val in calculation of uth drag partitioning
  real :: feff2     !< working val in calculation of uth drag partitioning
  real :: E         !< working val in calculation of flux per soiltype
  real :: R         !< working val in calculation of flux per soiltype
  real :: alpha     !< working val in calculation of flux per soiltype
  real :: gscale    !< working val in calculation of flux per soiltype
  real :: st1scale  !< working val in calculation of flux per soiltype
  real :: dflux     !< working val in various calculations
  real :: dif       !< working val in various calculations
  real :: fac       !< working val in various calculations
  real :: fluxfrac  !< working val in various calculations
  real :: massfrac   !< working val in various calculations
  real :: diam      !< working val in various calculations (particle diameter)
  !
  integer :: il    !< for iteration over ilga
  integer :: isoil !< for iteration over nsoils
  integer :: ibin  !< for iteration over nbins
  integer :: n     !< for iteration over nbins
  integer :: k     !< for iteration over nbins
  !
  !==================================================================
  !  switches for scheme options
  !
  !  soil property scheme (see duparm1_mod for details)
  !   1: include Asian soil types from Cheng 2008
  !   0: use Zobler soil types only
  integer, parameter :: solschm = 0
  !
  !  soil moisture scheme: 
  !   1: apply a soil moisture correction to uth following Fecan 1999
  !   0: do not apply a soil moisture correction
  integer, parameter :: wschm = 1
  !
  !  soil moisture adjustment cap for sandy soils (thresh_moist=0)
  !   0: like original scheme: if thresh_moist=0, uth_scale_moist=1
  !   1: if thresh_moist=0, uth_scale_moist is capped at 2
  integer, parameter :: wschm_sand = 1
  !
  !  soil fraction adjustment: 
  !   0: like original bulk scheme (bug): scale soil types 1-6 by stNN
  !   1: bugfix: scale by stNN*(1-spot)
  !  -1: like original PAM scheme (bug): as setting 1 but instead of 
  !      scaling soil type 1 by st01, scale by 1-sum(st02-st17)
  integer, parameter :: soilscalefix = 1 
  !
  !  paleo lake size distribution: 
  !   0: like original scheme
  !        zspd <= 10 m/s: size distn from soil type 10
  !        zspd  > 10 m/s: size distn from soil type 11
  !   1: introduce smooth transition
  !        zspd < 9 m/s:      size distn from soil type 10
  !        9 < zspd < 11 m/s: mix of soil types 10 and 11 
  !        zspd > 11 m/s:     size distn from soil type 11
  integer, parameter :: spotsize = 1
  !
  !==================================================================

  ustar(:) = ustarbs(:) * 100. ! convert to cgs

  !--------------------------------------------------------------------
  !
  !  Step 1: Calculate the surface roughness adjustment that will be 
  !          applied to uth in each grid cell [M1997 eqn 15-17].
  !          The equations are for a double drag partitioning, but 
  !          we are using the same (climatological) roughness lengths 
  !          for z01 (most common roughness element) and z02 
  !          (sparse, large rougness elements). More damningly, the 
  !          original code sets x12=0 and f_eff=1 - so we aren't 
  !          doing any adjustment at all! I'm including the possibility
  !          here in case we later pick a better x12.
  !

  do il = 1, ilga 
    z01 = suz0(il)
    z02 = suz0(il)
    if (z01==0. .or. z01<z0s) then ! if z01!=z02 we would check them both 
      uth_scale_drag(il) = 0.
    else 
      feff1 = 1 - (log(z01/z0s) / log(0.35 * (10./z0s)**0.8))
      if (x12==0) then 
        feff2 = 1.
      else 
        feff2 = 1 - (log(z02/z01) / log(0.35 * (x12/z01)**0.8))
      end if
      uth_scale_drag(il) = 1. / (feff1 * feff2)
    end if 
  end do
   
  !
  !  Finished calculating scale factor for drag adjustment 
  !--------------------------------------------------------------------


  !--------------------------------------------------------------------
  !
  !  Step 2: Calculate the soil moisture adjustment that will be 
  !          applied to uth in each grid cell. [Fecan 1999 eqn 15.]
  !
  !          Controlled by switch wschm; if wschm=0, do not apply 
  !          the moisture correction.
  !
  !          Calculated separately for each soil type: depends on clay
  !          content of the soil, which is given by solspe(12,isoil).
  !

  ! if wschm==1, apply soil moisture correction
  if (wschm==1) then  

    ! calculate threshold moisture level for each soil type
    do isoil = 1, nsoils 
      percent_clay = solspe(12,isoil) * 100.
      thresh_moist(isoil) = 0.0014 * percent_clay**2 + 0.17 * percent_clay
    end do 

    ! calculate actual soil moisture in each gridcell
    ! if no land or below freezing, set to zero
    do il = 1, ilga
      if (flnd(il) > 0. .and. gt(il) > 273.15) then
        actual_moist(il) = smfr(il) / rhop * 100. 
        if (actual_moist(il)>100.) actual_moist(il) = 100. 
      else 
        actual_moist(il) = 0. 
      end if
    end do 

    ! calculate scale factor for each soil type in each gridcell
    do isoil = 1, nsoils 
      do il = 1, ilga 
        if (actual_moist(il) > thresh_moist(isoil)) then 
          dif = actual_moist(il)-thresh_moist(isoil)
          uth_scale_moist(isoil,il) = sqrt(1 + 1.21 * (dif**0.68))
          ! options for how to handle sandy soils with thresh_moist=0
          if (thresh_moist(isoil)==0) then
            if (wschm_sand==0) then
              uth_scale_moist(isoil,il) = 1. 
            else if (wschm_sand==1) then
              uth_scale_moist(isoil,il) = min(uth_scale_moist(isoil,il),2.)
            else
              write(6,*) 'Undefined wschm_sand setting'
              call xit('dustflux',-1)
            end if
          end if
        else 
          uth_scale_moist(isoil,il) = 1. 
        end if 
      end do 
    end do 

  ! if wschm==0, do not apply a soil moisture correction to uth
  else 
    do isoil = 1, nsoils 
      do il = 1, ilga 
        uth_scale_moist(isoil,il) = 1.
      end do 
    end do 

  end if ! end conditional on wschm
  !
  !  Finished calculating scale factor for soil moisture adjustment 
  !--------------------------------------------------------------------


  !--------------------------------------------------------------------
  !  Step 3: Define a mask for potential sources: 
  !          - is land, with nonzero bare fraction and not too much snow
  !          - has nonzero wind friction velocity to generate dust
  !          - uth_scale_drag is nonzero (if zero, would yield flux=0)
  !            (don't need to check uth_scale_moist because >=1.)
  !
  do il = 1, ilga 
    if (flnd(il)          ==0. .or. &
        barefrac(il)      ==0. .or. &
        fn(il)            >0.1 .or. &
        smfr(il)          >w0  .or. &
        ustar(il)         ==0. .or. &
        uth_scale_drag(il)==0.) then 
      dust_mask(il) = 0
    else 
      dust_mask(il) = 1 
    end if 
  end do 
  !
  !  Finished calculating dust mask.
  !--------------------------------------------------------------------


  !--------------------------------------------------------------------------
  !  Step 4: Calculate size-resolved vertical dust flux from each grid cell.  
  !          Steps 4a-b follow Marticorena 1995/1997, then we apply a size 
  !          distribution as described in step 4c.
  !
  !       a. Calculate total horizontal flux for each soil type 
  !          (integrated over particle size)
  !       b. Calculate total vertical flux from all soil types as 
  !          sum (flux from soil type N)*(alpha for soil type N)
  !       c. Calculate size-resolved vertical flux by distributing  
  !          flux emitted from one size bin into all smaller size bins, 
  !          proportional to size distribution of parent soil.
  !


  ! which soil types do we calculate fluxes for? 
  ! always do 1, 2, 3, 4, 6 for base soils and 10 for paleo lakes
  ! never do 5, 7 (almost no content), 8, 9 (organics and ice), 
  ! or 11, 12 (other paleo lake sources - only use for size distn)
  ! if solschm==1, include the asian soils (13-17)
  if (solschm==0) then 
    calc_soil_flux = [1,1,1,1,0,1,0,0,0,1,0,0,0,0,0,0,0]
  else 
    calc_soil_flux = [1,1,1,1,0,1,0,0,0,1,0,0,1,1,1,1,1]
  end if 

  ! Step 4a: total horizontal dust flux for each soil type
  !          [M1995 eqn 34 / M1997 eqn 5] 
  !
  ! Gtot = E (rhoa/g)(ustar)**3 * integral [(1+R)(1-R**2)dSrel(Dp)dDp]
  !   E = ratio of erodible to total surface 
  !   ustar = wind friction velocity 
  !   R = (threshold wind friction velocity) / (wind friction velocity)
  !   dSrel(Dp) = fraction of the erodible surface that could emit particles of size Dp
  !   dSrel(Dp)dDp = term "srel(ibin)" from duinit

  ! 4a-i: First, just calculate the integrand 
  !
  ! Looping over soil type first then gridcell so that we only have to check 
  ! whether to calculate flux for each soil type once, instead of once/gridcell. 

  do isoil = 1, nsoils 

    ! calc flux if we want this soil type
    if (calc_soil_flux(isoil)==1) then 
      do il = 1, ilga 

        ! if this gridcell is a potential dust source, calc integrand
        if (dust_mask(il)==1) then 

          do ibin = 1, nbins
 
            R = (uth(ibin) * uth_scale_drag(il) * uth_scale_moist(isoil,il)) / ustar(il)
            if (R>=1) then ! ustar<=threshold: no flux
              dflux = 0
            else 
              dflux = (1.+R) * (1.-R**2) * srel(isoil,ibin)
            end if
            fluxdist_by_soiltype(il,isoil,ibin) = dflux
          end do
          

        ! if it is not a potential dust source, don't bother calculating.
        else 
          fluxdist_by_soiltype(il,isoil,:) = 0.
        end if 

      end do ! done il=1,ilga

    ! if we don't want this soil type, just set to zero.
    else 
      do il = 1, ilga 
        fluxdist_by_soiltype(il,isoil,:) = 0. 
      end do 
    end if 

  end do ! done isoil=1,nsoil 


  !  4a-ii: Now go through and add the extra scale factors.
  !
  !  Again, the equation for horizontal flux is 
  !    Gtot = E (rhoa/g)(ustar)**3 * integral [(1+R)(1-R**2)dSrel(Dp)dDp]
  !  above we just calculated the integral so we still need E*rhoa/g*star**3.
  !
  !  We will also do the alpha scaling now, which converts the total horizontal 
  !  flux to a vertical flux (alpha = sandblasting efficiency = solspe(13,isoil)).
  !
  !  E: The flux of soil type N from gridcell il needs to be weighted by the 
  !  amount of soil type N that is present. If we were only using the zobler 
  !  soil textures, this would just be stNN (eg soil type 1 --> st01). 
  !  But we also have paleo lakes (abundance given by spot) and, if solschm=1, 
  !  the Asian soils to account for. So: 
  !     if solschm==0: 
  !        soil types 1-6: scale = stNN(il) * (1-spot(il))
  !        paleo lakes: scale = spot(il)
  !     if solschm==1: 
  !        soil types 1-6: scale = stNN(il) * (1-spot(il)-sum(st13(il) to st17(il)))
  !        soil types 13-17: scale = stNN(il) * (1-spot(il))
  !        paleo lakes: scale = spot(il)
  !  This assumes that the whole gridcell is covered in erodible soil. 
  !  Then we additionally scale by the bare (non-vegetated) fraction.
  !  Remember that we will eventually also scale by flnd, but not here 
  !  (for PAM we need to calculate PLA parameters before applying flnd).
  !
  !  Switches allow backwards compatibility in how this calculation is done.
  !  They deliberately reintroduce bugs so we can compare with results of the old scheme.
  !  Will remove these switches once testing is finished. 

  do il = 1, ilga 
    if (dust_mask(il)==1) then

      ! scale all soil types by (rhoa / g) * ustar**3 * alpha
      ! g is in SI, we're working in cgs hence g*100
      fac = rhoa / (grav*100.) * ustar(il)**3 
      do isoil = 1, nsoils
        fluxdist_by_soiltype(il,isoil,:) = fluxdist_by_soiltype(il,isoil,:) * fac * solspe(13,isoil)
      end do 

      ! scale zobler soil contributions by E
      if (solschm==0) then 
        ! E = stNN * gscale where gscale *should* be (1-spot)*barefrac.
        if (soilscalefix==0)  gscale = barefrac(il)
        if (soilscalefix==1)  gscale = (1. - spot(il)) * barefrac(il)
        if (soilscalefix==-1) gscale = (1. - spot(il)) * barefrac(il)
        ! to reproduce original PAM scheme, need option to replace st01 with weird normalizn.
        if (soilscalefix==-1) then
          st1scale = max(1.-st02(il)-st03(il)-st04(il)-st06(il),0.)
        else 
          st1scale = st01(il)
        end if
      ! don't worry about implementing the back-compatibility for solschm=1.
      else
        gscale = 1. - spot(il) - st13(il) - st14(il)  &
                    - st15(il) - st16(il) - st17(il)
      end if 
      fluxdist_by_soiltype(il,1,:) = fluxdist_by_soiltype(il,1,:) * st1scale * gscale
      fluxdist_by_soiltype(il,2,:) = fluxdist_by_soiltype(il,2,:) * st02(il) * gscale
      fluxdist_by_soiltype(il,3,:) = fluxdist_by_soiltype(il,3,:) * st03(il) * gscale
      fluxdist_by_soiltype(il,4,:) = fluxdist_by_soiltype(il,4,:) * st04(il) * gscale
      fluxdist_by_soiltype(il,6,:) = fluxdist_by_soiltype(il,6,:) * st06(il) * gscale

      ! scale paleo lake flux by E
      fluxdist_by_soiltype(il,10,:) = fluxdist_by_soiltype(il,10,:) * spot(il)

      ! if appropriate, scale Asian soil types by E
      if (solschm==1) then 
        fluxdist_by_soiltype(il,13,:) = fluxdist_by_soiltype(il,13,:) * st13(il) * (1-spot(il))
        fluxdist_by_soiltype(il,14,:) = fluxdist_by_soiltype(il,14,:) * st14(il) * (1-spot(il))
        fluxdist_by_soiltype(il,15,:) = fluxdist_by_soiltype(il,15,:) * st15(il) * (1-spot(il))
        fluxdist_by_soiltype(il,16,:) = fluxdist_by_soiltype(il,16,:) * st16(il) * (1-spot(il))
        fluxdist_by_soiltype(il,17,:) = fluxdist_by_soiltype(il,17,:) * st17(il) * (1-spot(il))
      end if

    end if  ! done conditional on dust_mask 
  end do  ! done il=1,ilga

  !  Step 4c: Calculate size-resolved vertical flux. Mass emitted from size bin n
  !           is distributed amongst all smaller size bins k<=n, with each bin 
  !           recieving flux proportional to the mass fraction of the emitting soil 
  !           in that size bin; ie, bin k recieves flux proportional to  mrel(k)/mcum(n)
  !           where dividing by mcum(n) ensures that the total mass is conserved.

  fluxdist(:,:) = 0.

  do il = 1, ilga
    if (dust_mask(il)==1) then

      ! add soil type contributions one at a time
      do isoil = 1,nsoils

        ! step through emitted size distribution
        ! in each step, distribute the emitted flux to all smaller size bins
        ! proportional to the mass distribution of this soil type.
        do n = 1,nbins  ! n = where flux is coming from
          if (fluxdist_by_soiltype(il,isoil,n)>0) then
            do k = 1,n    ! k = where flux is going to

              ! spot mass distn depends on wind speed
              if (isoil==10) then
                ! option 0: hard switch at zspd=10
                if (spotsize==0) then
                  if (zspdsbs(il)>10.) then
                    massfrac = mrel(11,k) / mcum(11,n)
                  else
                    massfrac = mrel(10,k) / mcum(10,n)
                  end if
                ! option 1: smooth transition over 9<zspd<11
                else if (spotsize==1) then
                  if (zspdsbs(il)<9) then
                    massfrac = mrel(10,k) / mcum(10,n)
                  else if (zspdsbs(il)>11) then
                    massfrac = mrel(11,k) / mcum(11,n)
                  else
                    fac = (zspdsbs(il)-9)/2.
                    massfrac = (1.-fac) * mrel(10,k) / mcum(10,n) + \
                                   fac  * mrel(11,k) / mcum(11,n) 
                  end if
                ! may add other options later?
                else
                  write(6,*) 'Undefined spotsize setting'
                  call xit('dustflux',-2)
                end if
              ! other soil types use their own size distn
              else
                massfrac = mrel(isoil,k) / mcum(isoil,n)
              end if
              ! add this flux contribution to bin k
              dflux =  fluxdist_by_soiltype(il,isoil,n) * massfrac
              fluxdist(il,k) = fluxdist(il,k) + dflux

            end do ! k
          end if ! flux(n)>0
        end do ! n
      end do ! isoil

    end if ! dust_mask
  end do ! il
 
  !  Finished calculating size-resolved vertical dust flux in each grid cell.
  !------------------------------------------------------------------------------------

  return
end subroutine dustflux
!> \file
