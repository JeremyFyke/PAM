subroutine cldphys(zclf,zrfln,clrfr,clrfs,zfrain,zfsnow,zfevap, &
                         zfsubl,zmlwc,zmratep,rh,rhc,hmn,qt,qr,qlr, &
                         zcdnc,qcwa,th,ph,zh,dp,almc,almx,dt,ilg,ilev, &
                         icase)
  !
  use sdphys
  use sdcode
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  real, intent(inout), dimension(ilg,ilev) :: qr !<
  real, intent(inout), dimension(ilg,ilev) :: qlr !<
  real, intent(inout), dimension(ilg,ilev) :: th !<
  real, intent(inout), dimension(ilg,ilev) :: zclf !<
  real, intent(in), dimension(ilg,ilev) :: ph !<
  real, intent(in), dimension(ilg,ilev) :: zh !<
  real, intent(in), dimension(ilg,ilev) :: almc !<
  real, intent(in), dimension(ilg,ilev) :: almx !<
  real, intent(in), dimension(ilg,ilev) :: dp !<
  real, intent(in), dimension(ilg,ilev) :: zcdnc !<
  real, intent(out), dimension(ilg,ilev) :: hmn !<
  real, intent(out), dimension(ilg,ilev) :: qt !<
  real, intent(out), dimension(ilg,ilev) :: rh !<
  real, intent(out), dimension(ilg,ilev) :: rhc !<
  real, intent(out), dimension(ilg,ilev) :: zmlwc !<
  real, intent(out), dimension(ilg,ilev) :: clrfr !<
  real, intent(out), dimension(ilg,ilev) :: clrfs !<
  real, intent(out), dimension(ilg,ilev) :: zfrain !<
  real, intent(out), dimension(ilg,ilev) :: zfsnow !<
  real, intent(out), dimension(ilg,ilev) :: zfevap !<
  real, intent(out), dimension(ilg,ilev) :: zfsubl !<
  real, intent(out), dimension(ilg,ilev) :: zmratep !<
  real, intent(out), dimension(ilg,ilev) :: qcwa !<
  real, intent(out), dimension(ilg) :: zrfln !<
  real, dimension(ilg,ilev) :: qtn !<
  real, dimension(ilg,ilev) :: hmnn !<
  real, dimension(ilg,ilev) :: cvar !<
  real, dimension(ilg,ilev) :: zcraut !<
  real, dimension(ilg,ilev) :: qcwvar !<
  real, dimension(ilg,ilev) :: cvsg !<
  real, dimension(ilg,ilev) :: cvdu !<
  real, dimension(ilg,ilev) :: zfrac !<
  real, dimension(ilg,ilev) :: qc !<
  real, dimension(ilg) :: pmbs !<
  real, dimension(ilg) :: rrl !<
  real, dimension(ilg) :: cpm !<
  real, dimension(ilg) :: almix !<
  real, dimension(ilg) :: dhldz !<
  real, dimension(ilg) :: drwdz !<
  real, dimension(ilg) :: flagest !<
  real, dimension(ilg) :: qcw !<
  real, dimension(ilg) :: ssh !<
  real, dimension(ilg) :: zclfrm !<
  real, dimension(ilg) :: zclfr !<
  real, dimension(ilg) :: zclrr !<
  real, dimension(ilg) :: zrnft !<
  real, dimension(ilg) :: zrclr !<
  real, dimension(ilg) :: zclfsm !<
  real, dimension(ilg) :: zclfs !<
  real, dimension(ilg) :: zsfln !<
  real, dimension(ilg) :: zclrs !<
  real, dimension(ilg) :: zsnft !<
  real, dimension(ilg) :: zsclr !<
  real, dimension(ilg) :: vtr !<
  real, dimension(ilg) :: zrpr !<
  real, dimension(ilg) :: zevp !<
  real, dimension(ilg) :: zxlb !<
  integer, parameter :: iter=10 !<
  integer, parameter :: ispcdnc=0 ! switch to specified cdnc
  real, parameter :: spcdnc=300.e+06 !<
  !
  esw(ttt) = exp(rw1+rw2/ttt)*ttt**rw3

  !
  !     * adiabatic core.
  !
  !     * total water mixing ratio and cloud water static energy.
  !
  do l=1,ilev
    qtn(:,l)=qr(:,ilev)+qlr(:,ilev)
    hmnn(:,l)=cpres*th(:,ilev)+grav*zh(:,ilev)-rl*qlr(:,ilev)
  end do
  facte=1./eps1-1.
  i2ndie=1
  flagest=1.
  cvsg=0.
  cvdu=0.
  zfrac=0.
  icvsg=1
  isubg=0
  icall=1
  do jk=1,ilev
    do il=1,ilg
      pmbs(il)=0.01*ph(il,jk)
      rrl(il)=rl
      cpm(il)=cpres
      almix(il)=max(almc(il,jk),almx(il,jk),10.)
      if (jk>1) then
        dz       =zh   (il,jk-1)-zh  (il,jk)
        dhldz(il)=(hmnn(il,jk-1)-hmnn(il,jk))/dz
        drwdz(il)=(qtn (il,jk-1)-qtn (il,jk))/dz
      else
        dhldz(il)=0.
        drwdz(il)=0.
      end if
    end do
    call statcld (qcw,zclf(1,jk),cvar(1,jk),zcraut(1,jk), &
                      qcwvar(1,jk),ssh,cvsg(1,jk),qtn(1,jk), &
                      hmnn(1,jk),zfrac(1,jk),cpm, &
                      pmbs,zh(1,jk),rrl,cvdu(1,jk),flagest, &
                      almix,dhldz,drwdz,i2ndie, &
                      dt,ilev,ilg,1,ilg,icvsg,isubg, &
                      jk,icall)
    !
    do il=1,ilg
      qcwa(il,jk)=qcw(il)
    end do
  end do
  !
  !     * total water mixing ratio and cloud water static energy.
  !
  qtn=qr+qlr
  hmnn=cpres*th+grav*zh-rl*qlr
  !
  !     * cloud fraction, evaporation, and condensation from statistical
  !     * cloud scheme.
  !
  facte=1./eps1-1.
  i2ndie=1
  flagest=1.
  cvsg=0.
  cvdu=0.
  zfrac=0.
  icvsg=1
  isubg=0
  icall=1
  do jk=1,ilev
    do il=1,ilg
      pmbs(il)=0.01*ph(il,jk)
      rrl(il)=rl
      cpm(il)=cpres
      almix(il)=max(almc(il,jk),almx(il,jk),10.)
      if (jk>1) then
        dz       =zh   (il,jk-1)-zh  (il,jk)
        dhldz(il)=(hmnn(il,jk-1)-hmnn(il,jk))/dz
        drwdz(il)=(qtn (il,jk-1)-qtn (il,jk))/dz
      else
        dhldz(il)=0.
        drwdz(il)=0.
      end if
    end do
    call statcld (qcw,zclf(1,jk),cvar(1,jk),zcraut(1,jk), &
                      qcwvar(1,jk),ssh,cvsg(1,jk),qtn(1,jk), &
                      hmnn(1,jk),zfrac(1,jk),cpm, &
                      pmbs,zh(1,jk),rrl,cvdu(1,jk),flagest, &
                      almix,dhldz,drwdz,i2ndie, &
                      dt,ilev,ilg,1,ilg,icvsg,isubg, &
                      jk,icall)
    !
    do il=1,ilg
      qcwi=zfrac(il,jk)*qcw(il)
      qcwl=(1.-zfrac(il,jk))*qcw(il)
      !
      !         * condensation and evaporation.
      !
      zcnd=qcw(il)-qlr(il,jk)
      zcnd=max(zcnd,-qlr(il,jk))
      ascl=1.
      if (zcnd>0. ) then
        ascl=min(max((qr(il,jk)-1.e-20)/zcnd,0.),1.)
      end if
      zcnd=ascl*zcnd
      !
      !         * update temperature, vapour, and condensate.
      !
      th(il,jk)=th(il,jk)+zcnd*rl/cpres
      qr(il,jk)=qr(il,jk)-zcnd
      qlr(il,jk)=qlr(il,jk)+zcnd
      !
      !         * relative humidity for all- and clear-sky. the relative
      !         * humidity is calculated based on the vapour pressure if the
      !         * saturation vapour pressure exceeds the total air pressure,
      !         * i.e. for conditions that do not permit formation of clouds.
      !         * otherwise, the relative humidity is calculated based on
      !         * SPECIFIC HUMIDITY (SEE CHAPTER 4 IN EMANUEL'S TEXTBOOK ON
      !         * convection) in order to permit calculations for clear-sky.
      !
      if (zclf(il,jk)<.99) then
        qc (il,jk)=(qr(il,jk)-zclf(il,jk)*ssh(il))/(1.-zclf(il,jk))
        rhc(il,jk)=min(max((qc(il,jk)*(1.+ssh(il)*facte))/(ssh(il)*(1.+qc(il,jk)*facte)),0.),1.)
        rh (il,jk)=zclf(il,jk)+(1.-zclf(il,jk))*rhc(il,jk)
      else
        qc (il,jk)=qr(il,jk)
        rh (il,jk)=1.
        rhc(il,jk)=rh(il,jk)
      end if
      !
      !         * diagnose liquid water static energy and total water
      !         * in the clear-sky environment of the cloud.
      !
      qt(il,jk)=qc(il,jk)
      hmn(il,jk)=cpres*th(il,jk)+grav*zh(il,jk)
    end do
  end do
  !
  !     * constants and intializations.
  !
  zsec=1.e-9
  zepclc=1.e-2
  api=3.1415926535897
  coaut=3.
  coacc=1.15
  cotmp1=coaut-2.
  cotmp2=coacc-1.
  zlvdcp=rl/cpres
  akr=141.4
  zka=0.024
  zrflnl_max=0.028
  facacc=1.
  zcons2=1./(dt*grav)
  rgasv=461.50
  epslim=0.001
  zxsec=1.-1.e-12
  zmratep=0.
  zmlwc=0.
  clrfr=0.
  clrfs=0.
  zfrain=0.
  zfsnow=0.
  zfevap=0.
  zfsubl=0.
  zclfr=0.
  zrfln=0.
  zclfs=0.
  zsfln=0.
  zclrr=0.
  zclrs=0.
  do jk=1,ilev
    zsr=0.
    do il=1,ilg
      !
      !     * rain area fraction from maximum/random cloud overlap assumption.
      !     * only clouds that are subject to warm rain processes are
      !     * considered.
      !
      zclfrm(il)=zclfr(il)
      if (zrfln(il) > 1.e-20) then
        zclfr(il)=zclf(il,jk)
      else
        zclfr(il)=0.
      end if
      if (zclfrm(il)<1. ) then
        zclrr(il)=zclrr(il)*(1.-max(zclfr(il),zclfrm(il))) &
                            /(1.-zclfrm(il))
      end if
      zrnft(il)=1.-zclrr(il)
      !
      !      * fraction of grid cell for which clear-sky is affected by rain.
      !
      zrclr(il)=min(max(zrnft(il)-zclfr(il),0.),1.)
      !
      !     * snow area fraction from maximum/random cloud overlap assumption.
      !     * only clouds that are affected by snow are considered.
      !
      zclfsm(il)=zclfs(il)
      if (zsfln(il) > 1.e-20) then
        zclfs(il)=zclf(il,jk)
      else
        zclfs(il)=0.
      end if
      if (zclfsm(il)<1. ) then
        zclrs(il)=zclrs(il)*(1.-max(zclfs(il),zclfsm(il))) &
                            /(1.-zclfsm(il))
      end if
      zsnft(il)=1.-zclrs(il)
      !
      !      * fraction of grid cell for which clear-sky is affected by snow.
      !
      zsclr(il)=min(max(zsnft(il)-zclfs(il),0.),1.)
      !
      !      * rain water mixing ratio from rainfall rate (from rotstayn)
      !
      zrho0=ph(il,jk)/(rgas*th(il,jk))
      zqrho0=1.3/zrho0
      zxrp1=0.
      vtr(il)=0.
      if (zrnft(il)>zepclc) then
        zrflnl=zrfln(il)/zrnft(il)
        zrflnl=min(zrflnl,zrflnl_max)
        if (zrflnl>1.e-20) then
          alambr=714.*(1.2/zrho0)**(1./9.)*zrflnl**(-0.22)
          vtr(il)=1.94*akr*sqrt(1.2/(zrho0*alambr))
          zxrp1=zrflnl/(zrho0*vtr(il))
        end if
      end if
      !
      !      * autoconversion and accretion. 4 different autoconversion
      !      * parameterizations are available.
      !
      zxlb(il)=qlr(il,jk)
      if (zclf(il,jk)>zepclc .and. zxlb(il)>zsec) then
        zxlb(il)=qlr(il,jk)/zclf(il,jk)
      else
        zxlb(il)=qlr(il,jk)
      end if
      if (ispcdnc == 1) then
        cdnc=spcdnc
      else
        cdnc=zcdnc(il,jk)
      end if
      if (zxlb(il)*zclf(il,jk)>=zsec) then
        if (icase <= 3) then
          !
          !          * parameterization by wood (2005)
          !
          if (icase == 1) then
            !            * with constant cloud droplet number.
            !
            cdnr=120.e+06
            cdnp=0.
            facautn=1.3e+09
          else if (icase == 2) then
            !            * original wood parameterization.
            !
            cdnr=0.
            cdnp=1.
            facautn=1.3e+09
          else if (icase == 3) then
            !            * with parameters specified according to liu and daum (2004).
            !
            cdnr=0.
            cdnp=1.
            facautn=1.08e+10
          end if
          cdne=(cdnr**(1.-cdnp))*cdnc**cdnp
          rvol=1.e+06*(3.*zxlb(il)/(4.*api*rhoh2o*cdne))**(1./3.)
          beta6=((rvol+3.)/rvol)**(1./3.)
          r6=beta6*rvol
          r6c=7.5/(zxlb(il)**(1./6.)*sqrt(r6))
          ep=facautn*(beta6**6)
          if (r6 >= r6c) then
            faaut=zcraut(il,jk)*ep/cdne
          else
            faaut=0.
          end if
        else if (icase == 4) then
          !          * khairoutdinov and kogan (2000)
          !
          coaut=2.47
          cotmp1=coaut-2.
          facaut=2.5
          faaut=facaut*zcraut(il,jk)*1350.
          faaut=faaut*(cdnc/1.e+06)**(-1.79)
        else
          call xit('CLDPHYS',-1)
        end if
        !
        !        * initial guess and subsequent iterations.
        !
        zqest1=(zxlb(il)**(1.-coaut) &
               -dt*faaut*(1.-coaut))**(1./(1.-coaut))
        zqest=min(max(zqest1,zsec),zxlb(il))
        faacc=0.
        if (zxrp1>zsec) then
          faacc=facacc*67.*zxrp1**coacc
          zqest2=(zxlb(il)**(1.-coacc) &
                 -dt*faacc*(1.-coacc))**(1./(1.-coacc))
          zqest=max(min(zqest,zqest2),zsec)
          apk=-log(zqest/zxlb(il))/dt
          if (zqest<zxlb(il) .and. apk>0. ) then
            alpha=((1.-zqest/zxlb(il))*zxlb(il)/(apk*dt)-zqest) &
                  /(zxlb(il)-zqest)
            alpha=min(max(alpha,0.),1.)
            do it=1,iter
              aqhat =alpha*zxlb(il)+(1.-alpha)*zqest
              aqhat1=aqhat**cotmp1
              aqhat2=aqhat**cotmp2
              aterm1=faaut*aqhat1*zxlb(il)+faacc*aqhat2
              aterm2=faaut*aqhat1*zqest   +faacc*aqhat2
              aexpf =exp(-faacc*aqhat2*dt)
              afun=aterm1*zqest-aexpf*aterm2*zxlb(il)
              dqhdq=1.-alpha
              aterm3=faaut*cotmp1*aqhat1*dqhdq/aqhat
              aterm4=faacc*cotmp2*aqhat2*dqhdq/aqhat
              adfun=aterm1+zqest*(aterm3*zxlb(il)+aterm4) &
                    +aexpf*zxlb(il)*(dt*aterm4*aterm2 &
                                -aterm3*zqest+faaut*aqhat1+aterm4)
              zqest=max(zqest-afun/adfun,zsec)
            end do
          end if
        end if
        zrpr(il)=min(zclf(il,jk)*zxlb(il), &
                      max(-zclf(il,jk)*(zqest-zxlb(il)),0.))
      else
        zrpr(il)=zclf(il,jk)*zxlb(il)
      end if
      if (zclf(il,jk)>zepclc) then
        zmratep(il,jk)=zrpr(il)/zclf(il,jk)
        zmlwc(il,jk)=zxlb(il)
      end if
      zzdrr=max(0.,zcons2*dp(il,jk)*zrpr(il))
      zrfln(il)=zrfln(il)+zzdrr
      zsr=zsr+zrfln(il)
      !
      !      * evaporation of rain below clouds (from lohmann).
      !
      zevp(il)=0.
      eps2=1.-eps1
      if (zsr > 0. .and. zrfln(il)>0. .and. zrclr(il)>0. &
          ) then
        zrflnl=zrfln(il)/zrnft(il)
        zrflnl=min(zrflnl,zrflnl_max)
        rhodz=dp(il,jk)/grav
        etmp=esw(th(il,jk))
        estref=0.01*ph(il,jk)*(1.-epslim)/(1.-epslim*eps2)
        if (etmp<estref) then
          esat=etmp
        else
          esat=estref
        end if
        qsw=eps1*esat/(0.01*ph(il,jk)-eps2*esat)
        rhcw=min(max((qc(il,jk)*(1.+qsw*facte)) &
                     /(qsw*(1.+qc(il,jk)*facte)),0.),1.)
        susatw=rhcw-1.
        zdv=2.21/ph(il,jk)
        zlv=zlvdcp*cpres
        zast=zlv*(zlv/(rgasv*th(il,jk))-1.)/(zka*th(il,jk))
        zbst=rgasv*th(il,jk)/(zdv*esat)
        zzepr1=870.*susatw*zrflnl**0.61/(sqrt(zrho0)*(zast+zbst))
        zzepr=zzepr1*rhodz
        zplim=-zxsec*zrfln(il)/zrnft(il)
        itotevp=0
        if (zzepr < zplim) then
          zzepr=zplim
          itotevp=1
        end if
        zevp(il)=-zzepr*dt*zrclr(il)/rhodz
        zevp(il)=min(zevp(il), &
                 max(zxsec*((1.-rhcw)*qc(il,jk))*zrclr(il),0.))
        zevp(il)=max(zevp(il),0.)
        zzepr=-zevp(il)*rhodz/dt
        zfrain(il,jk)=zfrain(il,jk)+zrfln(il)
        clrfr(il,jk)=zrclr(il)
        if (itotevp == 1) then
          zfevap(il,jk)=min(max(0.,-zzepr/zrfln(il)),1.)
        end if
        zrfln(il)=zrfln(il)+zzepr
      end if
      !
      !      * tendencies.
      !
      th(il,jk)=th(il,jk)-zevp(il)*rl/cpres
      qr(il,jk)=qr(il,jk)+zevp(il)
      qlr(il,jk)=qlr(il,jk)-zrpr(il)
    end do
  end do
  !
end subroutine cldphys

subroutine statcld (qcw,zclf,sigma,zcraut,qcwvar,ssh,cvsg, &
                          qt,hmn,zfrac,cpm,p,z,rrl,cons,crh, &
                          almix,dhldz,drwdz,i2ndie, &
                          ztmst,ilev,ilg,il1,il2,icvsg,isubg, &
                          lvl,icall)
  !
  !     * aug 16/2013 - k.vonsalzen. cosmetic change to abort condition
  !     *                            where now is qcw>qt instead of
  !     *                            qcw>=qt. this does not change
  !     *                            the answer but prevents infrequent
  !     *                            crashes with small downward
  !     *                            moisture fluxes causing very small
  !     *                            negative total water.
  !     * jul 31/2013 - m.lazare.    cosmetic change to pass in lvl
  !     *                            and icall to aid in future debugging.
  !     * jun 25/2013 - k.vonsalzen. new version for gcm17:
  !     *                            - second indirect effect parameter
  !     *                              i2ndie passed in and used.
  !     *                            - function zcr replaces look-up
  !     *                              table zcr to calculate autoconversion
  !     *                              efficiency.
  !     * apr 29/2012 - k.vonsalzen. previous version statcld4 for gcm16:
  !     *                            eliminate clouds and condensate if
  !     *                            cloud fraction or condensate mixing
  !     *                            ratio too low to ensure consistent
  !     *                            results for cloud fraction and cloud
  !     *                            condensate.
  !     * mar 25/2009 - l.solheim.   revised cosmetic change:
  !     *                            - use real*4 :: or real*8 :: argument to
  !     *                              "ERF", depending on the value of
  !     *                              "MACHINE", so will work seamlessly on
  !     *                              pgi compiler as well
  !     * dec 19/2007 - k.vonsalzen/ previous version statcld3 for gcm15g/h/i:
  !     *               m.lazare.    - eliminate unphysical results
  !     *                              by not permitting the inferred
  !     *                              water vapour mixing ratio (qcw)
  !     *                              to exceed a threshold (defined
  !     *                              by qcwmax).
  !     *                            - passes in adelt from physics
  !     *                              as ztmst instead of ztmst=2.*delt.
  !     * jan 13/2007 - k.vonsalzen. calculate normalized cloud water
  !     *                            variance to be used in cloud
  !     *                            inhomogeneity (qcwvar).
  !     * jun 19/2006 - m.lazare.  new version for gcm15f:
  !     *                          - cosmetic: use variable instead of
  !     *                            constant in intrinsics such as "MAX",
  !     *                            so that can compile in 32-bit mode
  !     *                            with real*8.
  !     * may 06/2006 - m.lazare/  previous version statcld for gcm15e.
  !     *               k.vonsalzen:

  !
  !     * this subroutine performs the bulk of the statistical cloud
  !     * scheme based on chaboureau and bechthold (c &b). it takes as
  !     * input liquid static energy and total water, and outputs
  !     * condensed water/ice, cloud fraction, the variance of mellors
  !     * variable ("S"), the efficiency factor for autoconversion
  !     * from cloud water to rain water, and the saturation specific
  !     * humidity.
  !
  !**** ***************************************************************
  !     * dictionary of variables:
  !
  !     * output:
  !     * ------
  !
  !     * qcw:     total condensed water/ice (both phases) in kg/kg.
  !     * zclf:    cloud fraction (dimensionless)
  !     * SIGMA:   VARIANCE OF MELLOR'S VARIABLE S IN KG/KG
  !     * zcraut:  efficiency of autoconversion from cloud water to
  !     *          rain water.
  !     * QCWVAR:  NORMALIZED CLOUD WATER VARIANCE (<W'**2>/<W>**2)
  !     *          (dimensionless).
  !     * ssh:     saturation specific humidity in kg/kg
  !     * cvsg:    contribution to total variance of s from convective
  !     *          processes in kg/kg (only if switch icvsg=1,
  !     *          otherwise it is input !).
  !
  !     * input:
  !     * -----
  !
  !     * qt:     total water (both phases) in kg/kg.
  !     * hmn:    total liquid static energy in joules/kg.
  !     * zfrac:  fraction of ice phase.
  !     * cpm:    specific heat in joules/(kg-degk).
  !     * p:      mid-layer pressure in mbs.
  !     * z:      mid-layer height above ground in metres.
  !     * pblt:   layer index of top of pbl.
  !     * rrl:    water/ice weighted latent heat in joules/kg.
  !     * cons:   field contributing to variance from convection.
  !     * crh:    flag (0/1) to control calculation.
  !     * almix:  mixing length for c &b parameterization in metres.
  !     * dhldz:  total water vertical gradient in (m-1).
  !     * drwdz:  liquid static energy gradient in joules/(kg-m). &
  !**** ***************************************************************
  !
  use sdphys
  use fpdef
  !
  implicit real   (a-h,o-z),       integer (i-n)
  !
  real  , dimension(ilg), intent(out) :: qcw !<
  real  , dimension(ilg), intent(out) :: zclf !<
  real  , dimension(ilg), intent(out) :: sigma !<
  real  , dimension(ilg), intent(out) :: zcraut !<
  real  , dimension(ilg), intent(out) :: qcwvar !<
  real  , dimension(ilg), intent(out) :: ssh !<
  real  , dimension(ilg), intent(out) :: cvsg !<
  real  , dimension(ilg), intent(in)  :: hmn !<
  real  , dimension(ilg), intent(in)  :: qt !<
  real  , dimension(ilg), intent(in)  :: p !<
  real  , dimension(ilg), intent(in)  :: z !<
  real  , dimension(ilg), intent(in)  :: cpm !<
  real  , dimension(ilg), intent(in)  :: zfrac !<
  real  , dimension(ilg), intent(in)  :: cons !<
  real  , dimension(ilg), intent(in)  :: crh !<
  real  , dimension(ilg), intent(in)  :: rrl !<
  real  , dimension(ilg), intent(in)  :: almix !<
  real  , dimension(ilg), intent(in)  :: dhldz !<
  real  , dimension(ilg), intent(in)  :: drwdz !<
  !
  real*4 :: r4val !<
  real*8 :: r8val !<
  integer :: machine !<
  !
  esw(ttt)    = exp(rw1+rw2/ttt)*ttt**rw3
  esi(ttt)    = exp(ri1+ri2/ttt)*ttt**ri3
  !
  data zero,one /0., 1./
  !==============================================================================================
  !     * parameters.
  !
  zepclc=1.e-2
  zsec=1.e-9
  csigma=0.2
  yfr=0.50
  sqrt2=sqrt(2.)
  pi=3.141592653589793
  sqrt2pi=sqrt(2.*pi)
  q1min1=-3.
  q1min2=tan((zepclc-0.5)/0.36)/1.55
  q1min=max(q1min1,q1min2)
  q1minm=q1min/2.
  q1max=2.
  q1maxm=q1max/2.
  expm1=exp(-1.)
  qdelt=2./30.
  tausig=21600.
  sigfac=exp(-ztmst/tausig)
  eps2=1.-eps1
  machine=1
  !
  !     * initialization.
  !
  ilbad=0
  do il=il1,il2
    qcw   (il)=0.
    zclf  (il)=0.
    zcraut(il)=1.
    sigma (il)=0.
    ssh   (il)=0.
  end do
  !
  do il=il1,il2
    if (crh(il)/=0. ) then
      !
      !         * temperature under clear-sky conditions as first guess.
      !
      tx=(hmn(il)-grav*z(il))/cpm(il)
      tl=tx
      !
      !         * water vapour saturation mixing ratio under clear-sky conditions.
      !
      est=(1.-zfrac(il))*esw(tx)+zfrac(il)*esi(tx)
      rss=eps1*est/( p(il)-eps2*est)
      drssdt=eps1*p(il) &
                   *((1.-zfrac(il))*esw(tx)*(rw3-rw2/tx) &
                        +zfrac(il) *esi(tx)*(ri3-ri2/tx)) &
                    /(tx*(p(il)-eps2*est)**2)
      rsstl=rss
      drssdtl=drssdt
      !
      !         * account for cloud water/ice if saturation. use
      !         * series reversion and iterate.
      !
      if (rss<qt(il) ) then
        !
        !           * first iteration.
        !
        hmnpr=cpm(il)*tx+grav*z(il)-hmn(il)
        dhmnpr=cpm(il)
        rc=qt(il)-rss
        hmnpr=hmnpr-rrl(il)*rc
        dhmnpr=dhmnpr+rrl(il)*drssdt
        tx=tx-hmnpr/dhmnpr
        est=(1.-zfrac(il))*esw(tx)+zfrac(il)*esi(tx)
        rss=eps1*est/( p(il)-eps2*est)
        drssdt=eps1*p(il) &
                   *((1.-zfrac(il))*esw(tx)*(rw3-rw2/tx) &
                        +zfrac(il) *esi(tx)*(ri3-ri2/tx)) &
                    /(tx*(p(il)-eps2*est)**2)
        !
        !           * second iteration.
        !
        hmnpr=cpm(il)*tx+grav*z(il)-hmn(il)
        dhmnpr=cpm(il)
        rc=qt(il)-rss
        hmnpr=hmnpr-rrl(il)*rc
        dhmnpr=dhmnpr+rrl(il)*drssdt
        tx=tx-hmnpr/dhmnpr
        est=(1.-zfrac(il))*esw(tx)+zfrac(il)*esi(tx)
        rss=eps1*est/( p(il)-eps2*est)
        drssdt=eps1*p(il) &
                   *((1.-zfrac(il))*esw(tx)*(rw3-rw2/tx) &
                        +zfrac(il) *esi(tx)*(ri3-ri2/tx)) &
                    /(tx*(p(il)-eps2*est)**2)
        !
        !           * third iteration.
        !
        hmnpr=cpm(il)*tx+grav*z(il)-hmn(il)
        dhmnpr=cpm(il)
        rc=qt(il)-rss
        hmnpr=hmnpr-rrl(il)*rc
        dhmnpr=dhmnpr+rrl(il)*drssdt
        tx=tx-hmnpr/dhmnpr
        est=(1.-zfrac(il))*esw(tx)+zfrac(il)*esi(tx)
        rss=eps1*est/( p(il)-eps2*est)
        drssdt=eps1*p(il) &
                   *((1.-zfrac(il))*esw(tx)*(rw3-rw2/tx) &
                        +zfrac(il) *esi(tx)*(ri3-ri2/tx)) &
                    /(tx*(p(il)-eps2*est)**2)
        !
        !           * temperature-derivative of rss for t=tl. the derivative
        !           * is used in a taylor series approximation to determine the
        !           * water vapour saturation mixing ratio at temperature tx
        !           * (i.e. ambient temperature) about tl (i.e. liquid water
        !           * temperature).
        !
        if (tx/=tl .and. rss > rsstl) then
          drssdt=(rss-rsstl)/(tx-tl)
        else
          drssdt=drssdtl
          rss=rsstl
        end if
      end if
      !
      !         * save final itteration of saturation specific humidity for
      !         * use else where in calculation relative humidities.
      !
      ssh(il)=rss
      if (isubg==1) then
        !
        !           * a and b parameters for statistical cloud scheme.
        !
        apa=1./(1.+rrl(il)*drssdt/cpm(il))
        apb=apa*drssdt
        !
        !           * determine variance based on local approach (chaboureau and
        !           * bechthold).
        !
        sigmacb=csigma*almix(il)* &
                    abs(apa*drwdz(il)-apb*dhldz(il)/cpm(il))
        !
        if (icvsg==1) then
          !
          !             * calculate convective contribution to variance.
          !             * this must be output because of "AGEING".
          !             * note ** this is only done once near the beginning of the
          !             *         physics, due to the "AGEING" calculation (ie
          !             *         ONE DOESN'T WANT MULTIPLE AGEING PER TIMESTEP FOR
          !             *         each physics routine which calls this subroutine.
          !             *         this is controlled by the switch "ICVSG").
          !
          if (cons(il)>0.) then
            cvsg(il)=3.e-03*cons(il)/apa
            ! old            cvsg(il)=1.e-05*apa
          else
            cvsg(il)=cvsg(il)*sigfac
          end if
        end if
        !
        !           * add convective contribution to variance.
        !
        sigmasum=sigmacb+cvsg(il)
        !
        !           * limit variance to avoid unphysical cases with large variances
        !           * an low mean values for the total water probability distribution.
        !
        sigmamax=yfr*apa*qt(il)/2.
        sigma(il)=min(sigmasum,sigmamax)
      end if
      !
      !         * cloud fraction and cloud water content based on chaboureau
      !         * AND BECHTHOLD'S STATISTICAL CLOUD SCHEME AND AUTOCONVERSION
      !         * SCALING FACTOR BASED ON MELLORS'S STATISTICAL CLOUD SCHEME
      !         * (for the 2.47th moment of the total water probability
      !         * distribution).
      !
      qcwt=(qt(il)-rsstl)
      if (isubg == 1 .and. sigma(il) > zsec) then
        qcwt=qcwt*apa
        q1=qcwt/sigma(il)
        q1m=q1/2.
        indx=nint((q1/2.+2.)/qdelt)+1
        if (q1<q1min) then
          zclf(il)=0.
          qcw (il)=0.
          zcraut(il)=zcr(q1minm,i2ndie)
          qcwvar(il)=0.
        else if (q1>=q1min .and. q1<0. ) then
          zclf(il)=0.5+0.36*atan(1.55*q1)
          qcw (il)=sigma(il)*exp(1.2*q1-1.)
          zcraut(il)=zcr(q1m,i2ndie)
          !
          if (machine==2) then
            r4val=q1m/sqrt2
            ar=.5*(1.+aerf(r4val))
          else
            r8val=q1m/sqrt2
            ar=.5*(1.+aerf(r8val))
          end if
          !
          aexp=exp(-.5*q1m**2)
          ql=ar*q1m+aexp/sqrt2pi
          qlvar=ar*(1.+(q1m-ql)**2)+aexp*(q1m/sqrt2pi-ql)
          qcwvar(il)=qlvar/ql**2
        else if (q1>=0. .and. q1<=q1max) then
          zclf(il)=0.5+0.36*atan(1.55*q1)
          qcw (il)=sigma(il)*(expm1+0.66*q1+0.086*q1**2)
          zcraut(il)=zcr(q1m,i2ndie)
          !
          if (machine==2) then
            r4val=q1m/sqrt2
            ar=.5*(1.+aerf(r4val))
          else
            r8val=q1m/sqrt2
            ar=.5*(1.+aerf(r8val))
          end if
          !
          aexp=exp(-.5*q1m**2)
          ql=ar*q1m+aexp/sqrt2pi
          qlvar=ar*(1.+(q1m-ql)**2)+aexp*(q1m/sqrt2pi-ql)
          qcwvar(il)=qlvar/ql**2
        else
          zclf(il)=1.
          qcw (il)=qt(il)-rss
          zcraut(il)=1.
          qcwvar(il)=0.
        end if
        !
        !           * impose upper bound on cloud water. this is necessary since
        !           * the empirical fits on which the statistical cloud scheme is
        !           * is based may produce unphysical results under certain
        !           * circumstances (i.e. excessively large cloud water contents).
        !           * the approach here is not to allow the inferred water vapour
        !           * mixing ratio in the clear-sky to become smaller than a
        !           * given threshold (zsec).
        !
        qcwmax=max(qt(il)-((1.-zclf(il))*zsec+zclf(il)*rss),0.)
        if (q1>=q1min .and. q1<=q1max &
            .and. qcw(il)>=qcwmax) then
          qcw(il)=qcwmax
        end if
      else
        if (qcwt < 0. ) then
          zclf(il)=0.
          qcw (il)=0.
          zcraut(il)=zcr(q1minm,i2ndie)
          qcwvar(il)=0.
        else
          zclf(il)=1.
          qcw (il)=qt(il)-rss
          zcraut(il)=1.
          qcwvar(il)=0.
        end if
      end if
      qcw(il)=max(min(qcw(il),qt(il)),zero)
      zclf(il)=max(min(zclf(il),one),zero)
      !
      !         * eliminate cloudsand condensate if cloud fraction or
      !         * condensate mixing ratio too low to ensure consistent
      !         * results for cloud fraction and cloud condensate.
      !
      if (zclf(il)<0.01 .or. qcw(il)<1.e-12) then
        zclf(il)=0.
        qcw (il)=0.
        zcraut(il)=zcr(q1minm,i2ndie)
        qcwvar(il)=0.
      end if
      !
      !         * track unphysical values in preparation for aborting
      !         * (done outside loop in order to keep optimization).
      !
      if (isubg==1 .and. qcw(il)>qt(il) .and. ilbad==0) &
          then
        ilbad=il
        sigcbbad=sigmacb
        sigmaxbad=sigmamax
        qcwtbad=qcwt
      end if
    end if
  end do
  !
  !     * print out problem points and abort, if they exist.
  !
  if (ilbad/=0) then
    il=ilbad
    print*,'ICALL,LVL,IL,QCW,QT,RSS=',icall,lvl,ilbad,qcw(il), &
                qt(il),ssh(il)
    print*,'SIGMA,SIGMACB,CVSG,SIGMAMAX,ZCLF,ZCRAUT,QCWT=', &
                sigma(il),sigcbbad,cvsg(il),sigmaxbad,zclf(il), &
                zcraut(il),qcwtbad
    call xit('STATCLD5',-1)
  end if
  !
end subroutine statcld
function zcr(q1,imod)
  !
  !     * jun 26/2013 - k.vonsalzen.
  !
  !     * called by statcld5.
  !
  !     * ratio of moments of cloud liquid water content. the ratio
  !     * <qlwc**coeff>/<qlwc>**coeff is calculated by integrating
  !     * over a gaussian distribution using the statistical cloud
  !     * scheme by mellor (1977). for imod=0 -> coeff=2.47 and
  !     * for imod=1 -> coeff=3.
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  real :: zcr !<
  real, parameter :: q1min=-2. !<
  real, parameter :: q1max=2. !<
  integer, parameter :: inum=61 !<
  real, dimension(inum) :: zcrld !<
  real, dimension(inum) :: zcrkk !<
  real, dimension(inum) :: zcrr !<
  data zcrld / 8889.942, 6454.475, 4721.926, 3480.747, 2584.975, &
                   1934.007, 1457.707, 1106.815,  846.462,  652.041, &
                    505.868,  395.250,  311.001,  246.407,  196.574, &
                    157.888,  127.668,  103.925,   85.150,   70.220, &
                     58.278,   48.672,   40.903,   34.586,   29.420, &
                     25.173,   21.665,   18.752,   16.322,   14.284, &
                     12.568,   11.117,    9.883,    8.830,    7.928, &
                      7.152,    6.482,    5.900,    5.395,    4.953, &
                      4.567,    4.227,    3.927,    3.662,    3.427, &
                      3.218,    3.032,    2.866,    2.716,    2.582, &
                      2.462,    2.353,    2.254,    2.165,    2.084, &
                      2.011,    1.944,    1.883,    1.827,    1.776, &
                      1.729 /
  data zcrkk /  708.636,  560.461,  445.761,  356.524,  286.721, &
                    231.848,  188.502,  154.094,  126.637,  104.629, &
                     86.902,   72.556,   60.895,   51.368,   43.552, &
                     37.112,   31.781,   27.350,   23.650,   20.549, &
                     17.939,   15.733,   13.862,   12.269,   10.908, &
                      9.739,    8.733,    7.864,    7.111,    6.456, &
                      5.885,    5.385,    4.946,    4.559,    4.218, &
                      3.916,    3.649,    3.410,    3.198,    3.008, &
                      2.838,    2.685,    2.548,    2.424,    2.312, &
                      2.211,    2.119,    2.036,    1.961,    1.892, &
                      1.829,    1.772,    1.720,    1.672,    1.628, &
                      1.588,    1.551,    1.517,    1.485,    1.457, &
                      1.430 /
  !
  q1delt=(q1max-q1min)/real(inum-1)
  if (imod == 0) then
    zcrr=zcrkk
  else
    zcrr=zcrld
  end if
  !
  if (q1 < q1min) then
    zcr=zcrr(1)
  else if (q1 > q1max) then
    zcr=zcrr(inum)
  else
    q1v=(q1-q1min)/q1delt+1.
    ind=int(q1v)
    wgt=q1v-real(ind)
    zcr=wgt*zcrr(ind+1)+(1.-wgt)*zcrr(ind)
  end if
  !
end function zcr
