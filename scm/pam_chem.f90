subroutine xtchempam(xrow,th,qv, &
                           sgpp,dshj,shj,cszrow,pressg,iaind,ntracp, &
                           sfrc,ohrow,h2o2row,o3row,no3row, &
                           dox4row,doxdrow,noxdrow,zclf,zmratep,zfsnow, &
                           zfrain,zmlwc,zfevap,clrfr,clrfs,zfsubl,atau, &
                           itrwet,iso2,idms,ihpo,ztmst,lat,doy, &
                           ntrac,ilg,il1,il2,ilev)
  !
  !     * june 2, 2013 - k.vonsalzen. pla version of xtchemie.
  !
  use sdphys
  !
  implicit none
  !
  integer, intent(in) :: iso2 !<
  integer, intent(in) :: idms !<
  integer, intent(in) :: ihpo !<
  integer, intent(in) :: ntrac !<
  integer, intent(in) :: ilg !<
  integer, intent(in) :: il1 !<
  integer, intent(in) :: il2 !<
  integer, intent(in) :: ilev !<
  integer, intent(in) :: ntracp !<
  integer, intent(in) :: doy !<
  real, intent(in) :: ztmst !<

  real, dimension(ilg,ilev,ntrac), intent(inout) :: xrow !<
  real, dimension(ilg,ilev,ntrac), intent(inout) :: sfrc !<
  real, dimension(ilg,ilev), intent(in)    :: th !<
  real, dimension(ilg,ilev), intent(in)    :: qv !<
  real, dimension(ilg,ilev), intent(in)    :: dshj !<
  real, dimension(ilg,ilev), intent(in)    :: shj !<
  real, dimension(ilg), intent(in)    :: cszrow !<
  real, dimension(ilg), intent(in)    :: pressg !<
  real, dimension(ilg), intent(in)    :: lat !<
  real, dimension(ilg), intent(out)   :: atau !<

  ! species passed in vmr (dimensionless).
  real, dimension(ilg,ilev), intent(in)    :: ohrow !<
  real, dimension(ilg,ilev), intent(in)    :: h2o2row !<
  real, dimension(ilg,ilev), intent(in)    :: o3row !<
  real, dimension(ilg,ilev), intent(in)    :: no3row !<
  !
  real, dimension(ilg), intent(out)   :: dox4row !<
  real, dimension(ilg), intent(out)   :: doxdrow !<
  real, dimension(ilg), intent(out)   :: noxdrow !<

  ! arrays shared with cond in physics.
  real, dimension(ilg,ilev), intent(in)    :: zclf !<
  real, dimension(ilg,ilev), intent(in)    :: zfrain !<
  real, dimension(ilg,ilev), intent(in)    :: clrfr !<
  real, dimension(ilg,ilev), intent(in)    :: zfsnow !<
  real, dimension(ilg,ilev), intent(in)    :: zfevap !<
  real, dimension(ilg,ilev), intent(in)    :: clrfs !<
  real, dimension(ilg,ilev), intent(in)    :: zfsubl !<
  real, dimension(ilg,ilev), intent(inout) :: zmratep !<
  real, dimension(ilg,ilev), intent(inout) :: zmlwc !<

  ! control index arrays for tracers.
  integer, intent(in) , dimension(ntrac) :: itrwet !<
  !
  !     * internal work arrays:
  !
  !     * general work arrays for xtchemie5
  !
  real  ,  dimension(ilg,ilev,ntrac)  :: zxte !<
  real  ,  dimension(ilg,ilev,ntrac)  :: xcld !<
  real  ,  dimension(ilg,ilev,ntrac)  :: xclr !<
  real  ,  dimension(ilg,ilev)  :: zxtp10 !<
  real  ,  dimension(ilg,ilev)  :: zxtp1c !<
  real  ,  dimension(ilg,ilev)  :: zhenry !<
  real  ,  dimension(ilg,ilev)  :: zzoh !<
  real  ,  dimension(ilg,ilev)  :: zzh2o2 !<
  real  ,  dimension(ilg,ilev)  :: zzo3 !<
  real  ,  dimension(ilg,ilev)  :: zzo2 !<
  real  ,  dimension(ilg,ilev)  :: zzno3 !<
  real  ,  dimension(ilg,ilev)  :: agthpo !<
  real  ,  dimension(ilg,ilev)  :: zrho0 !<
  real  ,  dimension(ilg,ilev)  :: zrhctox !<
  real  ,  dimension(ilg,ilev)  :: zrhxtoc !<
  real  ,  dimension(ilg,ilev)  :: zdep3d !<
  real  ,  dimension(ilg,ilev)  :: pdclr !<
  real  ,  dimension(ilg,ilev)  :: pdcld !<
  real  ,  dimension(ilg,ilev)  :: tmpscl !<
  real  ,  dimension(ilg,ilev)  :: xarow !<
  real  ,  dimension(ilg,ilev)  :: xcrow !<
  real  ,  dimension(ilg,ilev)  :: dxcdt !<
  real  ,  dimension(ilg,ilev)  :: dxadt !<
  real  ,  dimension(ilg,ilev)  :: dxdt !<
  real  ,  dimension(ilg)  :: zxtp1 !<
  real  ,  dimension(ilg)  :: zdayl !<
  real  ,  dimension(ilg,ilev), intent(out) :: sgpp !<
  !
  !     * work arrays used in oxistr3 only.
  !
  integer, parameter :: nage=1 !<
  integer, parameter :: neqp=13 !<
  integer, dimension(ntracp)    :: iaind !<
  !
  real, parameter :: ytau   = 1800. !<
  real, parameter :: zcthr  = 0.99 !<
  !       real, parameter :: ysmall = 9.e-30
  real, parameter :: ysmall = 1e-8 ! ??? smaller value causes division by zero
  real, parameter :: zero = 0 !<
  !-----------------------------------------------------------------------
  ! constants
  real, parameter :: zmin     = 1.e-20 !<
  real, parameter :: asrso4   = 0.9 !<
  real, parameter :: asrphob  = 0.0 !<
  real, parameter :: zk2i     = 2.0e-12 !<
  real, parameter :: zk2      = 4.0e-31 !<
  real, parameter :: zk2f     = 0.45 !<
  real, parameter :: zk3      = 1.9e-13 !<
  real, parameter :: zmolgs   = 32.064 !<
  real, parameter :: zmolgair = 28.84 !<
  real, parameter :: zavo     = 6.022045e+23 !<
  real, parameter :: znamair  = 1.e-03*zavo/zmolgair !<
  real, parameter :: ysphr    = 3600. !<
  real, parameter :: cszthr   = 0.01 ! cosine of zenith angle threshold to determine day/night     (0.01)
  !=======================================================================
  !     * define function for changing the units
  !     * from mass-mixing ratio to molecules per cm**3 and vice versa
  !
  real :: xtoc !<
  real :: ctox !<
  real :: x !<
  real :: y !<
  xtoc(x,y) = x*zavo*1e3/y
  ctox(x,y) = y/(zavo*1e3*x)
  !
  !     * x = density of air, y = mol weight in gramm
  !
  !       zfarr(zk,zh,ztpq)=zk*exp(zh*ztpq)

  ! local arrays
  integer :: il !<
  integer :: jk !<
  integer :: jt !<
  integer :: lonsl !<
  integer :: ii !<
  integer :: jj !<
  real :: factcon !<
  real :: pcons2 !<
  real :: pqtmst !<
  real :: zvdayl !<
  real :: zxtp1so2 !<
  real :: zso2 !<
  real :: ztk2 !<
  real :: zhil !<
  real :: ztk23b !<
  real :: zexp !<
  real :: zm !<
  real :: zdms !<
  real :: zxtp1dms !<
  real :: t !<
  real :: ztk1 !<
  real :: ztka !<
  real :: ztkb !<
  real :: scalf !<
  real :: fac !<
  real :: ztk3 !<
  real :: dec !<
  real :: cza !<
  real :: hran !<
  logical, dimension(ilg,ilev) :: zclft !<
  logical, dimension(ilg,ilev) :: sfrcn !<
  logical, dimension(ilg,ilev) :: sfrcp !<


  pcons2 = 1./(ztmst*grav)
  pqtmst = 1./ztmst
  !
  !     * define constant 2-d slices.
  !
  do jk=1,ilev
    do il=il1,il2
      zrho0  (il,jk)=shj(il,jk)*pressg(il)/(rgas*th(il,jk))
      zrhxtoc(il,jk)=xtoc(zrho0(il,jk),zmolgs)
      zrhctox(il,jk)=ctox(zrho0(il,jk),zmolgs)
    end do
  end do
  !
  !     * oxidant concentrations.
  !
  do jk=1,ilev
    do il=il1,il2
      !
      !       * convert to molecules/cm3 from vmr
      !
      factcon = zrho0(il,jk)*znamair
      zzoh  (il,jk)=ohrow  (il,jk)*factcon
      zzh2o2(il,jk)=h2o2row(il,jk)*factcon
      zzo3  (il,jk)=o3row  (il,jk)*factcon
      zzno3 (il,jk)=no3row (il,jk)*factcon
      !
      !       * oxygen concentration in molecules/cm3
      !
      zzo2  (il,jk)=0.21*1.e-06*factcon
    end do
  end do
  sgpp=0.
  !
  !     * background aging time scale for carbonaceous aerosol.
  !
  if (nage==0) then
    atau=36.*ysphr
  else
    atau=12.*ysphr
  end if
  !-----------------------------------------------------------------
  !     * hydrogen peroxide production and initialization.
  !
  !       do jk=1,ilev
  !         do il=il1,il2
  ! ! convert molecules/cm**3 to kg-s/kg
  !           agthpo(il,jk) = zzh2o2(il,jk) * 1.e+06 * zmolgs * 1.e-3 / (zavo * zrho0(il,jk))
  !         end do
  !       end do
  agthpo(il1:il2,:) = zzh2o2(il1:il2,:) * 1.e+06 * zmolgs * 1.e-3 / (zavo * zrho0(il1:il2,:))
  !
  !     * initial hydrogen peroxide mixing ratios for clear and cloudy sky.
  !

  !       tmpscl(il1:il2,:)=1.
  where ( (zclf(il1:il2,:) < zcthr) .and. ((1.-zclf(il1:il2,:)) < zcthr) )
    where     (sfrc(il1:il2,:,ihpo) < -ysmall)
      tmpscl(il1:il2,:)=-xrow(il1:il2,:,ihpo)*(1.-zclf(il1:il2,:))/sfrc(il1:il2,:,ihpo)
    else where (sfrc(il1:il2,:,ihpo) >  ysmall)
      tmpscl(il1:il2,:)= xrow(il1:il2,:,ihpo)*    zclf(il1:il2,:) /sfrc(il1:il2,:,ihpo)
    else where
      tmpscl(il1:il2,:)=0.
    end where
  else where
    tmpscl(il1:il2,:)=1.
  end where

  !       zclft = (zclf < zcthr) .and. ((1.-zclf) < zcthr)
  !       sfrcn = ( sfrc(:,:,ihpo) < -ysmall)
  !       sfrcp = ( sfrc(:,:,ihpo) >  ysmall)
  !       tmpscl(zclft) = 0.
  !       tmpscl(.not. zclft) = 1.0
  !       tmpscl(zclft .and. sfrcn) = -xrow(:,:,ihpo)*(1.-zclf)/sfrc(:,:,ihpo)
  !       tmpscl(zclft .and. sfrcp) =  xrow(:,:,ihpo)*(1.-zclf)/sfrc(:,:,ihpo)

  !       do il=il1,il2
  !           do jk=1,ilev
  !               if ( zclf(il,jk) < zcthr .and. (1.-zclf(il,jk)) < zcthr) then
  !                 if     ( sfrc(il,jk,ihpo) < -ysmall) then
  !                   tmpscl(il,jk)=-xrow(il,jk,ihpo)*(1.-zclf(il,jk))/sfrc(il,jk,ihpo)
  !                 else if ( sfrc(il,jk,ihpo) >  ysmall) then
  !                   if (abs(sfrc(il,jk,ihpo))<=ysmall) then
  !                       print '("In PAM-chem1: ",3i4,2es12.4,f6.3)',IL,JK,JT,SFRC(IL,JK,IHPO),YSMALL,ZCLF(IL,JK)               ! shouldn't be ! but... check YSMALL?
  !                       tmpscl(il,jk)=0.
  !                   else
  !                       tmpscl(il,jk)= xrow(il,jk,ihpo)*    zclf(il,jk) /sfrc(il,jk,ihpo)
  !                   end if
  !                 else
  !                   tmpscl(il,jk)=0.
  !                 end if
  !               else
  !                   tmpscl(il,jk)=1.
  !               end if
  !           end do
  !       end do

  tmpscl(il1:il2,:)=max(min(tmpscl(il1:il2,:),1.),0.)
  sfrc(il1:il2,:,ihpo)=tmpscl(il1:il2,:)*sfrc(il1:il2,:,ihpo)
  xarow=xrow(il1:il2,:,ihpo)
  xcrow=xrow(il1:il2,:,ihpo)
  where ( (zclf(il1:il2,:) < zcthr) .and. ((1.-zclf(il1:il2,:)) < zcthr) )
    xarow(il1:il2,:)=xarow(il1:il2,:)+sfrc(il1:il2,:,ihpo)/(1.-zclf(il1:il2,:))
    xcrow(il1:il2,:)=xcrow(il1:il2,:)-sfrc(il1:il2,:,ihpo)/    zclf(il1:il2,:)
  end where

  !     * change in concentration in cloudy and clear portions
  !     * of the grid cell by adjusting concentrations towards background
  !     * values.
  dxcdt(il1:il2,:)=-(1./max(ytau,ztmst))*(xcrow(il1:il2,:)-agthpo(il1:il2,:))
  dxadt(il1:il2,:)=-(1./max(ytau,ztmst))*(xarow(il1:il2,:)-agthpo(il1:il2,:))
  xcrow(il1:il2,:)=xcrow(il1:il2,:)+dxcdt(il1:il2,:)*ztmst
  xarow(il1:il2,:)=xarow(il1:il2,:)+dxadt(il1:il2,:)*ztmst

  !     * all-sky change.
  dxdt(il1:il2,:)=zclf(il1:il2,:)*dxcdt(il1:il2,:)+(1.-zclf(il1:il2,:))*dxadt(il1:il2,:)
  xrow(il1:il2,:,ihpo)=xrow(il1:il2,:,ihpo)+dxdt(il1:il2,:)*ztmst

  !     * adjust clear/cloudy concentration difference to account
  !     * for production of h2o2 in cloudy portion of the grid cell.
  sfrc(il1:il2,:,ihpo)=0.
  where (zclf(il1:il2,:) < zcthr .and. (1.-zclf(il1:il2,:)) < zcthr)
    sfrc(il1:il2,:,ihpo)=zclf(il1:il2,:)*(1.-zclf(il1:il2,:))*(xarow(il1:il2,:)-xcrow(il1:il2,:))
  end where
  !
  zxte(:,:,:)=0.
  !
  do jk=1,ilev
    do il=il1,il2
      zhenry(il,jk)=0.
      if (zclf(il,jk)<1.e-04.or.zmlwc(il,jk)<zmin) then
        zmratep(il,jk)=0.
        zmlwc(il,jk)=0.
      end if
    end do
  end do
  !
  !     * processes which are diferent inside and outside of clouds.
  !
  do jt=1,ntrac
    if (itrwet(jt)/=0 .and. jt/=iso2 .and. jt/=ihpo &
        .and. (jt<iaind(1) .or. jt>iaind(ntracp))) then
      do jk=1,ilev
        do il=il1,il2
          !
          !          * diagnose initial mixing ratios for clear and cloudy sky.
          !
          if (zclf(il,jk) < zcthr .and. (1.-zclf(il,jk)) < zcthr) then
            if     (sfrc(il,jk,jt) < -ysmall) then
              tmpscl(il,jk) = -xrow(il,jk,jt)*(1.-zclf(il,jk))/sfrc(il,jk,jt)
            else if (sfrc(il,jk,jt) >  ysmall) then
              if (abs(sfrc(il,jk,jt))<=ysmall) then
                print '("In PAM-chem2: ",3i4,2es12.4,f6.3)',IL,JK,JT,SFRC(IL,JK,JT),YSMALL,ZCLF(IL,JK)               ! shouldn't be ! but... check YSMALL?
                tmpscl(il,jk) = 0.
              else
                tmpscl(il,jk) =  xrow(il,jk,jt)*    zclf(il,jk) /sfrc(il,jk,jt)
              end if
            else
              tmpscl(il,jk)=0.
            end if
          else
            tmpscl(il,jk)=1.
          end if
          tmpscl(il,jk)=max(min(tmpscl(il,jk),1.),0.)
          sfrc(il,jk,jt)=tmpscl(il,jk)*sfrc(il,jk,jt)
          zxtp10(il,jk)=xrow(il,jk,jt)
          zxtp1c(il,jk)=xrow(il,jk,jt)
          if (zclf(il,jk) < zcthr .and. (1.-zclf(il,jk)) < zcthr) then
            zxtp10(il,jk)=zxtp10(il,jk)+sfrc(il,jk,jt)/(1.-zclf(il,jk))
            zxtp1c(il,jk)=zxtp1c(il,jk)-sfrc(il,jk,jt)/zclf(il,jk)
          end if
          zdep3d(il,jk)=0.
        end do
      end do
      !
      if (itrwet(jt)==1) then
        do jk=1,ilev
          do il=il1,il2
            zhenry(il,jk)=asrso4
          end do
        end do ! loop 334
      else
        do jk=1,ilev
          do il=il1,il2
            zhenry(il,jk)=asrphob
          end do
        end do ! loop 335
      end if
      !
      call wetdep4(ilg,il1,il2,ilev,ztmst, pcons2, zxtp10, &
                     zxtp1c,dshj,shj,pressg,th,qv, zmratep,zmlwc, &
                     zfsnow,zfrain,zdep3d,zclf,clrfr,zhenry, &
                     clrfs,zfevap,zfsubl,pdclr,pdcld)
      do jk=1,ilev
        do il=il1,il2
          zxtp1(il)=(1.-zclf(il,jk))*zxtp10(il,jk)+ zclf(il,jk)*zxtp1c(il,jk)
          zxtp1(il)=zxtp1(il)-zdep3d(il,jk)
          zxte(il,jk,jt)=(zxtp1(il)-xrow(il,jk,jt))*pqtmst
          xcld(il,jk,jt)=zxtp1c(il,jk)-pdcld(il,jk)
          xclr(il,jk,jt)=zxtp10(il,jk)-pdclr(il,jk)
        end do
      end do
      !
    end if
  end do ! loop 354
  ! !
  ! !     * calculate the day-length.
  ! !
  !       lonsl=il2/nlatj
  !       do jj=1,nlatj
  !         zvdayl=0.
  !         do ii=1,lonsl
  !           il=ii+(jj-1)*lonsl
  !           if (cszrow(il)>cszthr) then
  !             zvdayl=zvdayl+1.
  !           end if
  !         end do
  !         if (zvdayl>0.) zvdayl=real(lonsl)/zvdayl
  ! !
  !         do ii=1,lonsl
  !           il=ii+(jj-1)*lonsl
  !           zdayl(il)=zvdayl
  !         end do
  !       end do

  !    forsythe et al., a model comparison for daylength as a function of latitude and day of year, ecological :: modelling, 1995.
  !    https://www.sciencedirect.com/science/article/pii/030438009400034f
  !    https://gist.github.com/anttilipp/ed3ab35258c7636d87de6499475301ce
  !
  !     latinrad = np.deg2rad(lat)
  !     declinationofearth = 23.45*np.sin(np.deg2rad(360.0*(283.0+dayofyear)/365.0))
  !     if -np.tan(latinrad) * np.tan(np.deg2rad(declinationofearth)) <= -1.0:
  !         return 24.0
  !     elif -np.tan(latinrad) * np.tan(np.deg2rad(declinationofearth)) >= 1.0:
  !         return 0.0
  !     else:
  !         hourangle = np.rad2deg(np.arccos(-np.tan(latinrad) * np.tan(np.deg2rad(declinationofearth))))
  !         return 2.0*hourangle/15.0

  dec = 23.45*sin((2.0*(283.0+doy)/365.0)*3.1415926)/180.0*3.1415926        ! declination of earth in rad
  do il=il1,il2
    cza = -tan(lat(il)) * tan(dec)
    if     (cza <= -1.0) then
      zdayl(il) = 24.0
    else if (cza >= 1.0) then
      zdayl(il) = 0.0
    else
      hran = acos(cza) / 3.1415926 * 180.0                                  ! hour angle
      zdayl(il) = 2.0 * hran / 15.0
    end if
  end do
  zdayl = zdayl / 24.0

  !
  !     * day-time chemistry.
  !
  dox4row=0.
  doxdrow=0.
  noxdrow=0.
  do il=il1,il2
    if (cszrow(il)>cszthr .and. nage==1) atau(il) = 1.*ysphr
  end do
  do jk=1,ilev
    do il=il1,il2
      if (cszrow(il)>cszthr) then
        zxtp1so2=xrow(il,jk,iso2)+zxte(il,jk,iso2)*ztmst
        if (zxtp1so2<=zmin) then
          zso2=0.
        else
          ztk2=zk2*(th(il,jk)/300.)**(-3.3)
          zm=zrho0(il,jk)*znamair
          zhil=ztk2*zm/zk2i
          zexp=log10(zhil)
          zexp=1./(1.+zexp*zexp)
          ztk23b=ztk2*zm/(1.+zhil)*zk2f**zexp
          zso2=zxtp1so2*zrhxtoc(il,jk)*zzoh(il,jk)*ztk23b*zdayl(il)
          zso2=zso2*zrhctox(il,jk)
          zso2=min(zso2,zxtp1so2*pqtmst)
          zxte(il,jk,iso2)=zxte(il,jk,iso2)-zso2
        end if
        sgpp(il,jk)=zso2
        !
        zxtp1dms = xrow(il,jk,idms) + zxte(il,jk,idms)*ztmst
        if (zxtp1dms<=zmin) then
          zdms=0.
        else
          t=th(il,jk)
          !          ztk1=(t*exp(-234./t)+8.46e-10*exp(7230./t)+2.68e-10*exp(7810./t))/(1.04e+11*t+88.1*exp(7460./t))
          !
          !         * dms+oh->so2+mo2+ch2o (jpl 2010)
          !
          ztk1=1.2e-11*exp(-280./t)
          !
          !         * dms+oh+o2->0.75so2+0.25msa+mo2 (jpl 2010)
          !
          !          ztka=8.2e-39*exp(5376./t)
          ztka=exp(5376./t-87.69668)
          ztkb=1.05e-05*exp(3644./t)
          ztk2=ztka*zzo2(il,jk)/(1.0+ztkb*0.2095)
          zdms=zxtp1dms*zrhxtoc(il,jk)*zzoh(il,jk)*(ztk1+ztk2)*zdayl(il)
          zdms=zdms*zrhctox(il,jk)
          if (zdms > zxtp1dms*pqtmst) then
            scalf=zxtp1dms*pqtmst/zdms
            zdms=scalf*zdms
          end if
          zxte(il,jk,idms)=zxte(il,jk,idms)-zdms
          zxte(il,jk,iso2)=zxte(il,jk,iso2)+0.75*zdms
          sgpp(il,jk)=sgpp(il,jk)+0.25*zdms
        end if
        !
        fac=dshj(il,jk)*pressg(il)/grav
        dox4row(il)=dox4row(il)+fac*zso2
        doxdrow(il)=doxdrow(il)+fac*zdms
      end if
    end do ! loop 410
  end do ! loop 412
  !
  !     * night-time chemistry.
  !
  do il=il1,il2
    if (cszrow(il)<=cszthr .and. nage==1) atau(il) = 24.*ysphr
  end do
  do jk=1,ilev
    do il=il1,il2
      if (cszrow(il)<=cszthr) then
        zxtp1dms=xrow(il,jk,idms)+ zxte(il,jk,idms)*ztmst
        if (zxtp1dms<=zmin) then
          zdms=0.
        else
          !
          ! dms + no3 -> so2 + hno3 + mo2 + ch2o (jpl 2010)
          !
          !           ztk3=zk3*exp(520./th(il,jk))
          ztk3=1.9e-13*exp(530./th(il,jk))
          zdms=zxtp1dms*zrhxtoc(il,jk)*zzno3(il,jk)*ztk3
          zdms=zdms*zrhctox(il,jk)
          zdms=min(zdms,zxtp1dms*pqtmst)
          zxte(il,jk,idms)=zxte(il,jk,idms)-zdms
          zxte(il,jk,iso2)=zxte(il,jk,iso2)+zdms
          fac=dshj(il,jk)*pressg(il)/grav
          noxdrow(il)=noxdrow(il)+zdms*fac
        end if
      end if
    end do ! loop 414
  end do ! loop 416
  !
  !     * fraction of tracers in cloudy part of the grid cell.
  !
  do jt=1,ntrac
    do jk=1,ilev
      do il=il1,il2
        if (jt<iaind(1) .or. jt>iaind(ntracp) ) then
          xrow(il,jk,jt)=xrow(il,jk,jt)+zxte(il,jk,jt)*ztmst
          xrow(il,jk,jt)=max(xrow(il,jk,jt),zero)
          if (jt /= iso2 .and. jt /= ihpo) then
            if (itrwet(jt)/=0 .and. xrow(il,jk,jt) > zmin .and. zclf(il,jk) > 1.e-02) then
              sfrc(il,jk,jt)=0.
              if (zclf(il,jk) < zcthr .and. (1.-zclf(il,jk)) < zcthr) then
                sfrc(il,jk,jt)=zclf(il,jk)*(1.-zclf(il,jk))*(xclr(il,jk,jt)-xcld(il,jk,jt))
              end if
            else
              sfrc(il,jk,jt)=0.
            end if
          end if
        end if
      end do ! loop 420
    end do ! loop 421
  end do ! loop 422
  !
  return
end
