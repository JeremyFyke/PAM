subroutine xttemip(xemis, &
                   docem1,docem2,docem3,docem4, &
                   dbcem1,dbcem2,dbcem3,dbcem4, &
                   dsuem1,dsuem2,dsuem3,dsuem4, &
                   psuef1,psuef2,psuef3,psuef4, &
                   sairrow,ssfcrow,sbiorow,sshirow,sstkrow,sfirrow, &
                   bairrow,bsfcrow,bbiorow,bshirow,bstkrow,bfirrow, &
                   oairrow,osfcrow,obiorow,oshirow,ostkrow,ofirrow, &
                   fbbcrow,fairrow,pressg,dshj,zf,zfs,ztmst,levwf, &
                   levair,iso2,il1,il2,ilg,ilev,ntrac)

  ! ilga                  i       number of horizontal grid points
  ! il1:il2               i       range of horizontal grid point indices
  ! ilev                  i       number of vertical levels, where we count levels from the top to the bottom
  ! psuef                 i       fraction of so2 that is emitted as primary sulfate particles, i.e. converted to sulfate at the source
  ! pressg                i       surface pressure
  ! dshj                  i       vertical depth of the grid cells (hybrid variable),
  ! zf                    i       height (in m) of the grid cell interfaces
  ! ztmst                 i       time step (in sec).
  !
  ! the following fields are the 2d emission input fields:
  ! sairrow,ssfcrow,sbiorow,sshirow,sstkrow,sfirrow,  bairrow,bsfcrow,bbiorow,bshirow,bstkrow,bfirrow,  oairrow,osfcrow,obiorow,oshirow,ostkrow,ofirrow,
  ! where the first letter refers to the emitted species (b - bc, s - sulfur, o - organic aerosol) and the following 3 letters to the type of emissions
  ! (air - aircraft, sfc - surface emissions, bio - biomass burning emissions, shi - shipping emissions, stk - emissions from stacks, fir - 3d forest fire emissions).
  !
  ! xemis(:,:,iso2)       o       3d so2 emissions
  !
  ! emissions of primary aerosol species are saved in dbcem#  (bc), dsuem# (ammonium sulfate), docem# (organic aerosol),
  ! where the number (1..4) refers to the type of emissions (we use different size distributions for different sources).
  !
  implicit none
  !
  integer, intent(in) :: levwf !<
  integer, intent(in) :: levair !<
  integer, intent(in) :: iso2 !<
  integer, intent(in) :: il1 !<
  integer, intent(in) :: il2 !<
  integer, intent(in) :: ilg !<
  integer, intent(in) :: ilev !<
  integer, intent(in) :: ntrac !<
  real, intent(in) :: psuef1 !<
  real, intent(in) :: psuef2 !<
  real, intent(in) :: psuef3 !<
  real, intent(in) :: psuef4 !<
  real, intent(in) :: ztmst !<
  real, intent(in), dimension(ilg) :: pressg !<
  real, intent(in), dimension(ilg,ilev)  :: dshj !<
  real, intent(in), dimension(ilg,ilev)  :: zf !<
  real, intent(in), dimension(ilg,ilev+1) :: zfs !<
  real, intent(in), dimension(ilg,levwf) :: fbbcrow !<
  real, intent(in), dimension(ilg,levair) :: fairrow !<
  real, intent(in), dimension(ilg) :: sairrow !<
  real, intent(in), dimension(ilg) :: ssfcrow !<
  real, intent(in), dimension(ilg) :: sbiorow !<
  real, intent(in), dimension(ilg) :: sshirow !<
  real, intent(in), dimension(ilg) :: sstkrow !<
  real, intent(in), dimension(ilg) :: sfirrow !<
  real, intent(in), dimension(ilg) :: bairrow !<
  real, intent(in), dimension(ilg) :: bsfcrow !<
  real, intent(in), dimension(ilg) :: bbiorow !<
  real, intent(in), dimension(ilg) :: bshirow !<
  real, intent(in), dimension(ilg) :: bstkrow !<
  real, intent(in), dimension(ilg) :: bfirrow !<
  real, intent(in), dimension(ilg) :: oairrow !<
  real, intent(in), dimension(ilg) :: osfcrow !<
  real, intent(in), dimension(ilg) :: obiorow !<
  real, intent(in), dimension(ilg) :: oshirow !<
  real, intent(in), dimension(ilg) :: ostkrow !<
  real, intent(in), dimension(ilg) :: ofirrow !<
  real, intent(out), dimension(ilg,ilev) :: docem1 !<
  real, intent(out), dimension(ilg,ilev) :: docem2 !<
  real, intent(out), dimension(ilg,ilev) :: docem3 !<
  real, intent(out), dimension(ilg,ilev) :: docem4 !<
  real, intent(out), dimension(ilg,ilev) :: dbcem1 !<
  real, intent(out), dimension(ilg,ilev) :: dbcem2 !<
  real, intent(out), dimension(ilg,ilev) :: dbcem3 !<
  real, intent(out), dimension(ilg,ilev) :: dbcem4 !<
  real, intent(out), dimension(ilg,ilev) :: dsuem1 !<
  real, intent(out), dimension(ilg,ilev) :: dsuem2 !<
  real, intent(out), dimension(ilg,ilev) :: dsuem3 !<
  real, intent(out), dimension(ilg,ilev) :: dsuem4 !<
  real, intent(out), dimension(ilg,ilev,ntrac) :: xemis !<

  ! parameters
  real, parameter :: ws      = 32.064 !<
  real, parameter :: wso2    = 64.059 !<
  real, parameter :: wh2so4  = 98.073 !<
  real, parameter :: wnh3    = 17.030 !<
  real, parameter :: wamsul  = wh2so4+2.0*wnh3 ! h2so4 + 2nh3 = (nh4)2so4
  real, parameter :: wrat    = wamsul/wso2 !<
  real, parameter :: oc2pom  = 1.4 !<
  real, parameter :: grav    = 9.80616 !<
  real, parameter, dimension(0:6)  :: zwf  = [ 0. !<
  real, parameter, dimension(0:6)  :: 100. !<
  real, parameter, dimension(0:6)  :: 500. !<
  real, parameter, dimension(0:6)  :: 1000. !<
  real, parameter, dimension(0:6)  :: 2000. !<
  real, parameter, dimension(0:6)  :: 3000. !<
  real, parameter, dimension(0:6)  :: 6000.] !<
  real, parameter, dimension(0:25) :: zair = [ 0. !<
  real, parameter, dimension(0:25) :: 610. !<
  real, parameter, dimension(0:25) :: 1220. !<
  real, parameter, dimension(0:25) :: 1830. !<
  real, parameter, dimension(0:25) :: 2440. !<
  real, parameter, dimension(0:25) :: 3050. !<
  real, parameter, dimension(0:25) :: 3660. !<
  real, parameter, dimension(0:25) :: 4270. !<
  real, parameter, dimension(0:25) :: 4880. !<
  real, parameter, dimension(0:25) :: 5490. !<
  real, parameter, dimension(0:25) :: 6100. !<
  real, parameter, dimension(0:25) :: 6710. !<
  real, parameter, dimension(0:25) :: 7320. !<
  real, parameter, dimension(0:25) :: 7930. !<
  real, parameter, dimension(0:25) :: 8540. !<
  real, parameter, dimension(0:25) :: 9150. !<
  real, parameter, dimension(0:25) :: 9760. !<
  real, parameter, dimension(0:25) :: 10370. !<
  real, parameter, dimension(0:25) :: 10980. !<
  real, parameter, dimension(0:25) :: 11590. !<
  real, parameter, dimension(0:25) :: 12200. !<
  real, parameter, dimension(0:25) :: 12810. !<
  real, parameter, dimension(0:25) :: 13420. !<
  real, parameter, dimension(0:25) :: 14030. !<
  real, parameter, dimension(0:25) :: 14640. !<
  real, parameter, dimension(0:25) :: 15250.     ] !<

  ! local variables
  integer, dimension(ilg) :: llow !<
  integer, dimension(ilg) :: lhgh !<
  integer :: il !<
  integer :: l !<
  integer :: k !<
  real :: fact !<
  real :: facta(ilg,ilev) !<
  real :: sffe !<
  real :: bffe !<
  real :: offe !<
  real :: sbbe !<
  real :: bbbe !<
  real :: obbe !<
  real :: zmin !<
  real :: zmax !<
  real :: dz !<
  real :: wgt !<
  real :: ruh !<
  real :: rlh !<
  real :: dul !<

  ! check dimensions
  if (levwf  /=  6) call xit("XTTEMI",-1)
  if (levair /= 25) call xit("XTTEMI",-2)

  !-------------------------------------------------------------------
  ! surface emissions. insert 2d emissions into first model layer above ground
  do il=il1,il2
    facta(il,:) = ztmst*grav/(dshj(il,:)*pressg(il))
  end do

  do il=il1,il2
    fact = facta(il,ilev)  ! ztmst*grav/(dshj(il,ilev)*pressg(il))

    ! fossil-fuel surface emissions.
    sffe=max(ssfcrow(il)-sbiorow(il)-sshirow(il),0.)
    bffe=max(bsfcrow(il)-bbiorow(il)-bshirow(il),0.)
    offe=max(osfcrow(il)-obiorow(il)-oshirow(il),0.)
    xemis (il,ilev,iso2) = xemis (il,ilev,iso2) + sffe*fact*(1.-psuef2)
    dsuem2(il,ilev)      = dsuem2(il,ilev)      + sffe*fact/ztmst*psuef2*wamsul/ws
    dbcem2(il,ilev)      = dbcem2(il,ilev)      + bffe*fact/ztmst
    docem2(il,ilev)      = docem2(il,ilev)      + offe*fact/ztmst*oc2pom

    ! biomass/biofuel burning emissions.
    sbbe=sbiorow(il)
    bbbe=bbiorow(il)
    obbe=obiorow(il)
    xemis (il,ilev,iso2) = xemis (il,ilev,iso2) + sbbe*fact*(1.-psuef1)
    dsuem1(il,ilev)      = dsuem1(il,ilev)      + sbbe*fact/ztmst*psuef1*wamsul/ws
    dbcem1(il,ilev)      = dbcem1(il,ilev)      + bbbe*fact/ztmst
    docem1(il,ilev)      = docem1(il,ilev)      + obbe*fact/ztmst*oc2pom

    ! shipping surface emissions.
    sbbe=sshirow(il)
    bbbe=bshirow(il)
    obbe=oshirow(il)
    xemis (il,ilev,iso2) = xemis (il,ilev,iso2) + sbbe*fact*(1.-psuef4)
    dsuem4(il,ilev)      = dsuem4(il,ilev)      + sbbe*fact/ztmst*psuef4*wamsul/ws
    dbcem4(il,ilev)      = dbcem4(il,ilev)      + bbbe*fact/ztmst
    docem4(il,ilev)      = docem4(il,ilev)      + obbe*fact/ztmst*oc2pom
  end do

  !-------------------------------------------------------------------
  !     * determine layer corresponding to stack emissions (100-300m)
  !
  zmin=100.
  zmax=300.
  dz=zmax-zmin
  llow(:) = 0
  lhgh(:) = 0
  do l=ilev,1,-1
    do il=il1,il2
      if (zf(il,l) <= zmin) llow(il)=l
      if (zf(il,l) <= zmax) lhgh(il)=l
    end do
  end do

  !     * fossil-fuel stack emissions.
  do l=1,ilev
    do il=il1,il2
      fact = facta(il,l)  ! ztmst*grav/(dshj(il,l)*pressg(il))
      if (l==llow(il) .and. l==lhgh(il) ) then
        wgt=1.
      else if (l==lhgh(il) ) then
        wgt=(zmax-zf(il,l))/dz
      else if (l>lhgh(il) .and. l<llow(il) .and. l>1) then
        wgt=(zf(il,l-1)-zf(il,l))/dz
      else if (l==llow(il) .and. l> 1) then
        wgt=(zf(il,l-1)-zmin)/dz
      else
        wgt=0.
      end if
      if (wgt/=0) then
        xemis (il,l,iso2) = xemis(il,l,iso2) + wgt*sstkrow(il)*fact*(1.-psuef2)
        dsuem2(il,l)      = dsuem2(il,l)     + wgt*sstkrow(il)*fact/ztmst*psuef2*wamsul/ws
        dbcem2(il,l)      = dbcem2(il,l)     + wgt*bstkrow(il)*fact/ztmst
        docem2(il,l)      = docem2(il,l)     + wgt*ostkrow(il)*fact/ztmst*oc2pom
      end if
    end do
  end do

  !-------------------------------------------------------------------
  !     * open vegetation burning emissions
  !
  do k=1,levwf
    ruh = zwf(k)
    rlh = zwf(k-1)
    dul = ruh-rlh

    !       * determine layer corresponding to emissions.
    llow(:) = 0
    lhgh(:) = 0

    do l=ilev,1,-1
      do il=il1,il2
        if (zf(il,l) <= rlh)   llow(il)=l
        if (zf(il,l) <= ruh)   lhgh(il)=l
        if (rlh<=0.)           llow(il)=ilev
      end do
    end do
    do l=1,ilev
      do il=il1,il2
        if (fbbcrow(il,k)/=0) then
          fact = facta(il,l)  ! ztmst*grav/(dshj(il,l)*pressg(il))
          if (l==llow(il) .and. l==lhgh(il) ) then
            wgt=1.
          else if (l==lhgh(il) ) then
            wgt=( ruh-zf(il,l) )/dul
          else if (l>lhgh(il) .and. l<llow(il) .and. l>1) then
            wgt=(zf(il,l-1)-zf(il,l))/dul
          else if (l==llow(il) .and. l>1) then
            wgt=( zf(il,l-1)-rlh)/dul
          else
            wgt=0.
          end if
          if (wgt/=0) then
            xemis (il,l,iso2) = xemis(il,l,iso2) + wgt*sfirrow(il)*fact*fbbcrow(il,k)*(1.-psuef1)
            dsuem1(il,l)      = dsuem1(il,l)     + wgt*sfirrow(il)*fact*fbbcrow(il,k)/ztmst*psuef1*wamsul/ws
            dbcem1(il,l)      = dbcem1(il,l)     + wgt*bfirrow(il)*fact*fbbcrow(il,k)/ztmst
            docem1(il,l)      = docem1(il,l)     + wgt*ofirrow(il)*fact*fbbcrow(il,k)/ztmst*oc2pom
          end if
        end if
      end do
    end do
  end do

  !-------------------------------------------------------------------
  !     * aircraft emissions
  !
  do k=1,levair
    ruh = zair(k)
    rlh = zair(k-1)
    dul = ruh-rlh

    !       * determine layer corresponding to emissions.
    llow(:) = 0
    lhgh(:) = 0

    do l=ilev+1,1,-1
      do il=il1,il2
        if (zfs(il,l) <= rlh) llow(il)=l
        if (zfs(il,l) <= ruh) lhgh(il)=l
        if (rlh<=0.)          llow(il)=ilev
      end do
    end do
    do l=1,ilev
      do il=il1,il2
        if (fairrow(il,k)/=0) then
          fact = facta(il,l)  ! ztmst*grav/(dshj(il,l)*pressg(il))
          if (l==llow(il) .and. l==lhgh(il) ) then
            wgt=1.
          else if (l==lhgh(il) ) then
            wgt=(ruh-zfs(il,l))/dul
          else if (l>lhgh(il) .and. l<llow(il) .and. l>1) then
            wgt=(zfs(il,l-1)-zfs(il,l))/dul
          else if (l==llow(il) .and. l>1) then
            wgt=(zfs(il,l-1)-rlh)/dul
          else
            wgt=0.
          end if
          if (wgt/=0) then
            xemis (il,l,iso2) = xemis(il,l,iso2) + wgt*sairrow(il)*fact*fairrow(il,k)*(1.-psuef3)
            dsuem3(il,l)      = dsuem3(il,l)     + wgt*sairrow(il)*fact*fairrow(il,k)/ztmst*psuef3*wamsul/ws
            dbcem3(il,l)      = dbcem3(il,l)     + wgt*bairrow(il)*fact*fairrow(il,k)/ztmst
            docem3(il,l)      = docem3(il,l)     + wgt*oairrow(il)*fact*fairrow(il,k)/ztmst*oc2pom
          end if
        end if
      end do
    end do
  end do

end subroutine xttemip
