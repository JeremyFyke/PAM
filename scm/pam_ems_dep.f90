subroutine emidms(ddmsdt,focn,dmso,gt,zspd,dp,ilg,ilev)
  !
  !     focn - fraction of ocean
  !     dmso - dms concentration in water, nm
  !     gt   - surface temperature, k
  !     zspd - surface wind speed, m/s
  !     dp   - delta pressure, pa

  use sdphys
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  real, intent(in), dimension(ilg) :: focn !<
  real, intent(in), dimension(ilg) :: dmso !<
  real, intent(in), dimension(ilg) :: gt !<
  real, intent(in), dimension(ilg) :: zspd !<
  real, intent(in), dimension(ilg,ilev) :: dp !<
  real, intent(out), dimension(ilg) :: ddmsdt !<
  !
  !     * calculate dms emissions following liss+merlivat
  !     * dms seawater conc. from kettle et al.
  !     * limit zsst so formulation for schmidt number remains positive.
  !
  sstmax=36.
  do il=1,ilg
    zdmscon=dmso(il)*focn(il)
    zsst=min(gt(il)-273.15,sstmax)
    !
    !       * schmidt number according to saltzman et al. (1993).
    !
    zschmidt=2674.0-147.12*zsst+3.726*zsst**2-0.038*zsst**3
    !
    !       * gas transfer velocity at schmidt number of 600
    !       * according to nigtingale et al. (2000).
    !
    zkw=0.222*zspd(il)**2+0.333*zspd(il)
    !
    !       * gas transfer velocity at current schmidt number, airside
    !       * transfer velocity, and final transfer velocity (mcgillis
    !       * et al., 2000).
    !
    zkw=zkw*sqrt(600./zschmidt)
    amwr=18.0153/62.13
    ka=659.*zspd(il)*sqrt(amwr)
    alpha=exp(3525./(zsst+273.15)-9.464)
    gamma=1./(1.+ka/(alpha*zkw))
    zvdms=zkw*(1.-gamma)
    !
    !       * dms flux in kg/m2/sec, converted from nanomol/ltr*cm/hour.
    !
    zdmsemiss=zdmscon*zvdms*32.064e-11/3600.
    !
    !       * nanomol/ltr*cm/hour --> kg-s/m**2/sec
    !
    ddmsdt(il) = zdmsemiss*grav/dp(il,ilev)
  end do
  !
end subroutine emidms


subroutine wetdep4(ilg,il1,il2,ilev,ztmst, pcons2, pxtp10, &
                         pxtp1c,dshj,shj,pressg,th,qv,pmratep,zmlwc, &
                         pfsnow,pfrain,pdep3d,zclf,clrfr,phenry, &
                         clrfs,pfevap,pfsubl,pdclr,pdcld)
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
  !     *                              in intrinsics such as "MAX",
  !     *                              so that can compile in 32-bit mode
  !     *                              with real*8.
  !
  !   called from *xtchemie*
  !
  use sdphys
  !
  implicit none
  !
  integer, intent(in) :: ilg !<
  integer, intent(in) :: il1 !<
  integer, intent(in) :: il2 !<
  integer, intent(in) :: ilev !<
  real, intent(in) :: ztmst !<
  real, intent(in) :: pcons2 !<
  real, intent(in) :: zmlwc(ilg,ilev) !<
  real, intent(in) :: dshj(ilg,ilev) !<
  real, intent(in) :: shj(ilg,ilev) !<
  real, intent(in) :: pmratep(ilg,ilev) !<
  real, intent(in) :: pfsnow(ilg,ilev) !<
  real, intent(in) :: th(ilg,ilev) !<
  real, intent(in) :: pfevap(ilg,ilev) !<
  real, intent(in) :: zclf(ilg,ilev) !<
  real, intent(in) :: clrfr(ilg,ilev) !<
  real, intent(in) :: qv(ilg,ilev) !<
  real, intent(in) :: pfrain(ilg,ilev) !<
  real, intent(in) :: clrfs(ilg,ilev) !<
  real, intent(in) :: pfsubl(ilg,ilev) !<
  real, intent(in) :: phenry(ilg,ilev) !<
  real, intent(in)    , dimension(ilg) :: pressg !<
  real, intent(inout) :: pxtp10(ilg,ilev) !<
  real, intent(inout) :: pxtp1c(ilg,ilev) !<
  real, intent(out)   :: pdclr(ilg,ilev) !<
  real, intent(out)   :: pdcld(ilg,ilev) !<
  real, intent(out)   :: pdep3d(ilg,ilev) !<
  !
  integer :: il !<
  integer :: jk !<
  real, parameter :: zero=0 !<
  real, parameter :: one=1 !<
  real :: zdepr(ilg) !<
  real :: zdeps(ilg) !<
  real :: pdepr(ilg,ilev) !<
  real :: pdeps(ilg,ilev) !<
  real :: pqtmst !<
  real :: zcons1 !<
  real :: zcolleff !<
  real :: zmin !<
  real :: zep !<
  real :: rgasv !<
  real :: vtmpc1 !<
  real :: zicscav !<
  real :: zeps !<
  real :: zzeff !<
  real :: zftom !<
  real :: zrho0 !<
  real :: zbcscav !<
  real :: zmtof !<
  !====================================================================
  !     * physical constants
  !

  pqtmst=1./ztmst
  zcons1=5.2
  zcolleff=0.1
  zmin=1.e-20
  zep=1.
  rgasv=461.50
  vtmpc1=rgasv/rgas-1.
  !
  pdeps=0.
  pdepr=0.
  pdclr=0.
  pdcld=0.
  do il=il1,il2
    zdepr(il)=0.
    zdeps(il)=0.
  end do ! loop 100
  !
  !     * major vertical loop.
  !
  do jk=1,ilev
    do il=il1,il2
      pxtp1c(il,jk)=max(zero,pxtp1c(il,jk))
      pxtp10(il,jk)=max(zero,pxtp10(il,jk))
    end do ! loop 110
    !
    !   2  in-cloud scavenging (giorgi + chameides)
    !
    do il=il1,il2
      if (pmratep(il,jk)>zmin) then
        zicscav=pmratep(il,jk)/zmlwc(il,jk)
        zicscav=max(zero,min(one,zicscav))
        zeps=zep*phenry(il,jk)
        zicscav=zeps*zicscav
        !
        !           no scavenging in ice-clouds
        !
        pdepr(il,jk)=pdepr(il,jk)+pxtp1c(il,jk)*zicscav*zclf(il,jk)
        pdcld(il,jk)=pdcld(il,jk)+pxtp1c(il,jk)*zicscav
        !           pxtp1c(il,jk)=pxtp1c(il,jk)*(1.-zicscav)
      end if
    end do ! loop 120
    !
    !   3  below cloud scavenging for ice and water clouds.
    !
    do il=il1,il2
      if (pfsnow(il,jk)>zmin.and.clrfs(il,jk)>=0.05) then
        zzeff=zcolleff*3.
        zftom=1./(dshj(il,jk)*pressg(il)*pcons2)
        zrho0=pressg(il)*shj(il,jk)/(rgas*th(il,jk) &
                     *(1.+vtmpc1*qv(il,jk)))
        zbcscav=zcons1*zzeff*(pfsnow(il,jk)/clrfs(il,jk)) &
                   *zftom*zrho0
        zbcscav=max(zero,min(one,zbcscav))
        pdeps(il,jk)=pdeps(il,jk)+zbcscav*pxtp10(il,jk)* &
                         clrfs(il,jk)
        if (zclf(il,jk) < 0.99) then
          pdclr(il,jk)=pdclr(il,jk)+zbcscav*pxtp10(il,jk) &
                          *clrfs(il,jk)/(1.-zclf(il,jk))
        end if
      end if
    end do ! loop 140
    do il=il1,il2
      if (pfrain(il,jk)>zmin.and.clrfr(il,jk)>=0.05) then
        zzeff=zcolleff*3.
        zftom=1./(dshj(il,jk)*pressg(il)*pcons2)
        zrho0=pressg(il)*shj(il,jk)/(rgas*th(il,jk) &
                     *(1.+vtmpc1*qv(il,jk)))
        zbcscav=zcons1*zzeff*(pfrain(il,jk)/clrfr(il,jk)) &
                   *zftom*zrho0
        zbcscav=max(zero,min(one,zbcscav))
        pdepr(il,jk)=pdepr(il,jk)+zbcscav*pxtp10(il,jk)* &
                         clrfr(il,jk)
        if (zclf(il,jk) < 0.99) then
          pdclr(il,jk)=pdclr(il,jk)+zbcscav*pxtp10(il,jk) &
                          *clrfr(il,jk)/(1.-zclf(il,jk))
        end if
      end if
    end do ! loop 145
    do il=il1,il2
      zmtof=dshj(il,jk)*pressg(il)*pcons2
      zdepr(il)=zdepr(il)+pdepr(il,jk)*zmtof
      zdeps(il)=zdeps(il)+pdeps(il,jk)*zmtof
    end do
    !
    !   4  reevaporation. only complete evaporation of rrecip in the
    !      clear-sky portion of the grid cell that is affected by rain)
    !      will cause tracers to be released into the environment.
    !
    do il=il1,il2
      zftom=1./(dshj(il,jk)*pressg(il)*pcons2)
      pdeps(il,jk)=pdeps(il,jk)-zdeps(il)*zftom*pfsubl(il,jk)
      if (zclf(il,jk) < 0.99) then
        pdclr(il,jk)=pdclr(il,jk) &
                        -zdeps(il)*zftom*pfsubl(il,jk)/(1.-zclf(il,jk))
      end if
      zdeps(il)=zdeps(il)*(1.-pfsubl(il,jk))
    end do
    do il=il1,il2
      zftom=1./(dshj(il,jk)*pressg(il)*pcons2)
      pdepr(il,jk)=pdepr(il,jk)-zdepr(il)*zftom*pfevap(il,jk)
      if (zclf(il,jk) < 0.99) then
        pdclr(il,jk)=pdclr(il,jk) &
                        -zdepr(il)*zftom*pfevap(il,jk)/(1.-zclf(il,jk))
      end if
      zdepr(il)=zdepr(il)*(1.-pfevap(il,jk))
    end do
    do il=il1,il2
      pdep3d(il,jk)=pdep3d(il,jk)+pdepr(il,jk)+pdeps(il,jk)
      pdclr (il,jk)=min(pdclr(il,jk),pxtp10(il,jk))
      pdcld (il,jk)=min(pdcld(il,jk),pxtp1c(il,jk))
    end do
  end do ! loop 160
  !
  return
end

subroutine drydepg(xrow,flndrow,gtrowl,gtrowi,pressg,dshj,throw, &
                         shj,sicnrow,snorow,zsoi,qrow,hmfnrow, &
                         zfor,dd4,ztmst,iso2,ilg,il1,il2,ilev,ntrac)
  !
  !     this routine calculates the  dry deposition flux for so2.
  !
  use sdphys
  !
  implicit real   (a-h,o-z),       integer (i-n)

  real   :: gtrowl(ilg) !<
  real   :: gtrowi(ilg) !<
  real   :: dshj(ilg,ilev) !<
  real   :: pressg(ilg) !<
  real   :: shj(ilg,ilev) !<
  real   :: throw(ilg,ilev) !<
  real   :: sicnrow(ilg) !<
  real   :: snorow(ilg) !<
  real   :: qrow(ilg,ilev) !<
  real   :: xrow(ilg,ilev,ntrac) !<
  real   :: flndrow(ilg) !<
  real   :: hmfnrow(ilg) !<
  real   :: zvwc2 !<
  real   :: zvw02 !<
  real   :: zvwc4 !<
  real   :: zvw04 !<
  real   :: zsncri !<
  real   :: alfa !<
  real, dimension(ilg) :: zsoi !<
  real   :: zfor(ilg) !<
  real   :: dd4(ilg) !<
  !=====================================================================
  !     m water equivalent  critical snow height (from *surf*)
  zsncri=0.025
  !
  !     coefficients for zvdrd = function of soil moisture
  !
  zvwc2=(0.8e-2 - 0.2e-2)/(1. - 0.9)
  zvw02=zvwc2-0.8e-2
  zvwc4=(0.2e-2 - 0.025e-2)/(1. - 0.9)
  zvw04=zvwc4-0.2e-2
  !
  !*      2.    dry deposition.
  !             --- ----------
  t1s=273.16
  do il=il1,il2
    zrho0=shj(il,ilev)*pressg(il)/(rgas*throw(il,ilev))
    zzdp=zrho0*ztmst*grav/(dshj(il,ilev)*pressg(il))
    zmaxvdry=1./zzdp
    zvdrd1nl=0.
    zvdrd1l =0.
    !
    !      * dry deposition of so2, so4.
    !
    !      - sea(water or seaice) -
    if (flndrow(il)<1.) then
      !        - melting/not melting seaice-
      if (gtrowi(il)>=(t1s-0.1)) then
        zvd2ice=0.8e-2
        zvd4ice=0.2e-2
      else
        zvd2ice=0.1e-2
        zvd4ice=0.025e-2
      end if
      alfa=sicnrow(il)
      zvdrd1nl=(1.-alfa)*1.0e-2+alfa*zvd2ice
      zvdrd1nl=min(max(zvdrd1nl,0.),zmaxvdry)
    end if
    !
    !      - land -
    if (flndrow(il)>0.) then
      !        - non-forest areas -
      !        - snow/no snow -
      if (snorow(il)>zsncri) then
        !          - melting/not melting snow -
        if (hmfnrow(il)>0.) then
          zvd2nof=0.8e-2
          zvd4nof=0.2e-2
        else
          zvd2nof=0.1e-2
          zvd4nof=0.025e-2
        end if
      else
        !          - frozen/not frozen soil -
        if (gtrowl(il)<=t1s) then
          zvd2nof=0.2e-2
          zvd4nof=0.025e-2
        else
          !          - wet/dry -
          if (zsoi(il)>=0.99) then
            zvd2nof=0.8e-2
            zvd4nof=0.2e-2
          else if (zsoi(il)<0.9) then
            zvd2nof=0.2e-2
            zvd4nof=0.025e-2
          else
            zvd2nof=zvwc2*zsoi(il)-zvw02
            zvd4nof=zvwc4*zsoi(il)-zvw04
          end if
        end if
      end if
      zzfcrow=max(zfor(il),0.)
      zvdrd1l=zzfcrow*0.8e-2 &
                        +(1.-zzfcrow)*zvd2nof
      zvdrd1l=min(max(zvdrd1l,0.),zmaxvdry)
    end if
    zvdrd1 =flndrow(il)*zvdrd1l + (1.-flndrow(il))*zvdrd1nl
    !
    fac1nl = 1.-zvdrd1nl*zzdp
    fac1l  = 1.-zvdrd1l*zzdp
    fac1   = flndrow(il)*fac1l + (1.-flndrow(il))*fac1nl
    !
    !      * sulphate is done regardless of "IPAM".
    !
    xrow(il,ilev,iso2)=xrow(il,ilev,iso2)*fac1
    dd4(il)=xrow(il,ilev,iso2)*zvdrd1*zrho0
  end do ! loop 205
  !
  return
end


