subroutine xtchempam(xrow,th,qv, &
                           sgpp,dshj,shj,cszrow,zdayl,pressg,iaind,ntracp, &
                           ohrow,h2o2row,o3row,no3row, &
                           hno3row,nh3row, &
                           dox4row,doxdrow,noxdrow,zclf,zmratep,zfsnow, &
                           zfrain,zmlwc,zfevap,clrfr,clrfs,zfsubl,atau, &
                           itrwet,iso2,idms,ihpo,io3,inh3,ihno3,ztmst,nlatj, &
                           ntrac,ilg,il1,il2,ilev)
  !
  !     * june 2, 2013 - k.vonsalzen. pla version of xtchemie.
  !
  use sdphys
  !
  implicit none
  !
  integer, parameter :: nage=1
  integer, parameter :: ngas=4
  !
  real :: asrphob
  real :: asrso4
  real :: fac
  real :: factcon
  integer, intent(in) :: idms
  integer, intent(in) :: ihpo
  integer, intent(in) :: io3
  integer, intent(in) :: ihno3
  integer, intent(in) :: inh3
  integer, intent(in) :: il1
  integer, intent(in) :: il2
  integer, intent(in) :: ilev
  integer, intent(in) :: ilg
  integer, intent(in) :: iso2
  integer, intent(in) :: nlatj
  integer, intent(in) :: ntrac
  integer, intent(in) :: ntracp
  integer :: il
  integer :: ig
  integer :: ng
  integer :: iso4
  integer :: jk
  integer :: jt
  real :: one
  real :: pcons2
  real :: plarge
  real :: pqtmst
  real :: scalf
  real :: t
  real :: x
  real :: y
  real :: ysmall
  real :: ysphr
  real :: ytau
  real :: zavo
  real :: zcthr
  real :: zdms
  real :: zero
  real :: zexp
  real :: zfarr1
  real :: zfarr2
  real :: zfarr3
  real :: zfarr4
  real :: zh
  real :: zhil
  real :: zk
  real :: zk2
  real :: zk2f
  real :: zk2i
  real :: zk3
  real :: zm
  real :: zmin
  real :: zmolgair
  real :: zmolgs
  real :: znamair
  real :: zso2
  real :: ztk1
  real :: ztk2
  real :: ztk23b
  real :: ztk3
  real :: ztka
  real :: ztkb
  real, intent(in) :: ztmst
  real :: ztpq
  real :: zxtp1dms
  real :: zxtp1so2
  !
  real, intent(inout)   :: xrow(ilg,ilev,ntrac) !<
  !
  real, intent(in)   :: th  (ilg,ilev) !<
  real, intent(in)   :: qv  (ilg,ilev) !<
  real, intent(in)   :: dshj(ilg,ilev) !<
  real, intent(in)   :: shj (ilg,ilev) !<
  !
  real, intent(in)   :: cszrow(ilg) !<
  real, intent(in)   :: pressg(ilg) !<
  real, intent(inout)   :: atau(ilg) !<
  real, intent(in)    :: zdayl(ilg) !<
  real, intent(inout) :: sgpp(ilg,ilev) !<
  integer, intent(in) :: iaind(ntracp) !<
  !
  !     * species passed in vmr (dimensionless).
  !
  real, intent(in)   :: ohrow  (ilg,ilev) !<
  real, intent(in)   :: h2o2row(ilg,ilev) !<
  real, intent(in)   :: no3row (ilg,ilev) !<
  real, intent(in)   :: hno3row(ilg,ilev) !<
  real, intent(in)   :: nh3row (ilg,ilev) !<
  real, intent(in)   :: o3row  (ilg,ilev) !<
  !
  real, intent(inout)   :: dox4row(ilg) !<
  real, intent(inout)   :: doxdrow(ilg) !<
  real, intent(inout)   :: noxdrow(ilg) !<
  !
  !     * arrays shared with cond in physics.
  !
  real, intent(in)   :: zclf(ilg,ilev) !<
  real, intent(inout)   :: zmratep(ilg,ilev) !<
  real, intent(in)   :: zfrain(ilg,ilev) !<
  real, intent(in)   :: clrfr(ilg,ilev) !<
  real, intent(in)   :: zfsnow(ilg,ilev) !<
  real, intent(inout)   :: zmlwc(ilg,ilev) !<
  real, intent(in)   :: zfevap(ilg,ilev) !<
  real, intent(in)   :: clrfs(ilg,ilev) !<
  real, intent(in)   :: zfsubl(ilg,ilev) !<
  !
  !     * control index arrays for tracers.
  !
  integer, intent(in), dimension(ntrac) :: itrwet !<
  !
  !     * internal work arrays:
  !
  real  ,  dimension(ilg,ilev,ntrac)  :: zxte !<
  real  ,  dimension(ilg,ilev,ntrac)  :: xcld !<
  real  ,  dimension(ilg,ilev,ntrac)  :: xclr !<
  real  ,  dimension(ilg,ilev)  :: zxtp10 !<
  real  ,  dimension(ilg,ilev)  :: zxtp1c !<
  real  ,  dimension(ilg,ilev)  :: zhenry !<
  real  ,  dimension(ilg,ilev)  :: zso4 !<
  real  ,  dimension(ilg,ilev)  :: zzoh !<
  real  ,  dimension(ilg,ilev)  :: zzh2o2 !<
  real  ,  dimension(ilg,ilev)  :: zzo3 !<
  real  ,  dimension(ilg,ilev)  :: zzo2 !<
  real  ,  dimension(ilg,ilev)  :: zzno3 !<
  real  ,  dimension(ilg,ilev)  :: zzhno3 !<
  real  ,  dimension(ilg,ilev)  :: zznh3 !<
  real  ,  dimension(ilg,ilev)  :: agthpo !<
  real  ,  dimension(ilg,ilev)  :: agto3 !<
  real  ,  dimension(ilg,ilev)  :: agthno3 !<
  real  ,  dimension(ilg,ilev)  :: agtnh3 !<
  real  ,  dimension(ilg,ilev)  :: zrho0 !<
  real  ,  dimension(ilg,ilev)  :: zrhctox !<
  real  ,  dimension(ilg,ilev)  :: zrhxtoc !<
  real  ,  dimension(ilg,ilev)  :: dxdt !<
  real  ,  dimension(ilg)  :: za21 !<
  real  ,  dimension(ilg)  :: za22 !<
  real  ,  dimension(ilg)  :: zdt !<
  real  ,  dimension(ilg)  :: ze3 !<
  real  ,  dimension(ilg)  :: zfac1 !<
  real  ,  dimension(ilg)  :: zf_o3 !<
  real  ,  dimension(ilg)  :: zh2o2m !<
  real  ,  dimension(ilg)  :: zso2m !<
  real  ,  dimension(ilg)  :: zso4m !<
  real  ,  dimension(ilg)  :: zsumh2o2 !<
  real  ,  dimension(ilg)  :: zsumo3 !<
  real  ,  dimension(ilg)  :: zxtp1 !<
  real  ,  dimension(ilg)  :: zza !<
  real  ,  dimension(ilg,ilev,ngas)  :: agtg !<
  integer, dimension(ngas) :: indxg !<
  !
  data ytau / 1800. /
  data zcthr / .99 /
  data ysmall / 9.e-30 /
  !
  data zero,one,plarge /0., 1., 1.e+02/
  data zfarr1,zfarr2,zfarr3,zfarr4 /8.e+04, -3650., 9.7e+04, 6600./
  !=======================================================================
  !     * define function for changing the units
  !     * from mass-mixing ratio to molecules per cm**3 and vice versa
  !
  real :: xtoc
  real :: ctox
  real :: zfarr
  xtoc(x,y)=x*6.022e+20/y
  ctox(x,y)=y/(6.022e+20*x)
  !
  !     * x = density of air, y = mol weight in gramm
  !
  zfarr(zk,zh,ztpq)=zk*exp(zh*ztpq)
  !-----------------------------------------------------------------------
  !
  !     * constants.
  !
  pcons2=1./(ztmst*grav)
  pqtmst=1./ztmst
  zmin=1.e-20
  asrso4 = 0.9
  asrphob= 0.
  zk2i=2.0e-12
  zk2=4.0e-31
  zk2f=0.45
  zk3=1.9e-13
  zmolgs=32.064
  zmolgair=28.84
  zavo=6.022e+23
  znamair=1.e-03*zavo/zmolgair
  ysphr=3600.
  !
  !     * define constant 2-d slices.
  !
  do jk=1,ilev
    do il=il1,il2
      zrho0(il,jk)=shj(il,jk)*pressg(il)/(rgas*th(il,jk))
      zrhxtoc(il,jk)=xtoc(zrho0(il,jk),zmolgs)
      zrhctox(il,jk)=ctox(zrho0(il,jk),zmolgs)
    end do
  end do ! loop 100
  !
  !     * oxidant concentrations.
  !
  do jk=1,ilev
    do il=il1,il2
      !
      !       * convert to molecules/cm3 from vmr
      !
      factcon = zrho0(il,jk)*1.e-03*zavo/zmolgair
      zzoh  (il,jk)=ohrow  (il,jk)*factcon
      zzh2o2(il,jk)=h2o2row(il,jk)*factcon
      zzo3  (il,jk)=o3row  (il,jk)*factcon
      zzno3 (il,jk)=no3row (il,jk)*factcon
      zzhno3(il,jk)=hno3row(il,jk)*factcon
      zznh3 (il,jk)=nh3row (il,jk)*factcon
      !
      !       * oxygen concentration in molecules/cm3
      !
      zzo2 (il,jk)=0.21*1.e-06*factcon
    end do
  end do ! loop 115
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
  do jk=1,ilev
    do il=il1,il2
      !
      !---    convert molecules/cm**3 to kg-s/kg
      !
      agthpo(il,jk) = zzh2o2(il,jk) * 32.06e-03 * 1.e+06 &
                        / (6.022045e+23 * zrho0(il,jk))
      agto3(il,jk) = zzo3(il,jk) * 32.06e-03 * 1.e+06 &
                        / (6.022045e+23 * zrho0(il,jk))
      !
      !---    convert molecules/cm**3 to kg/kg, total concentrations
      !---    of nitric acid and ammonia, including all associated/dissolved species.
      !
      agthno3(il,jk) = zzhno3(il,jk) * 63.01e-03 * 1.e+06 &
                        / (6.022045e+23 * zrho0(il,jk))
      agtnh3(il,jk) = zznh3(il,jk) * 17.03e-03 * 1.e+06 &
                        / (6.022045e+23 * zrho0(il,jk))
    end do
  end do
  !
  !     * indices and concentrations of tracers with specified
  !     * background concentrations.
  !
  indxg(1)=ihpo
  indxg(2)=io3
  indxg(3)=inh3
  indxg(4)=ihno3
  agtg(:,:,1)=agthpo(:,:)
  agtg(:,:,2)=agto3(:,:)
  agtg(:,:,3)=agtnh3(:,:)
  agtg(:,:,4)=agthno3(:,:)
  !
  !     * initial gas-phase species mixing ratios for clear and cloudy sky
  !     * for tracers with specified background concentrations.
  !
  do ng=1,ngas
    ig=indxg(ng)
    dxdt(il1:il2,:)=-(1./max(ytau,ztmst)) &
                    *(xrow(il1:il2,:,ig)-agtg(il1:il2,:,ng))
    xrow(il1:il2,:,ig)=xrow(il1:il2,:,ig)+dxdt(il1:il2,:)*ztmst
  end do 
  !
  do jt=1,ntrac
    do jk=1,ilev
      do il=il1,il2
        zxte(il,jk,jt)=0.
      end do
    end do
  end do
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
  jt=iso2
  !
  !     * day-time chemistry.
  !
  dox4row=0.
  doxdrow=0.
  noxdrow=0.
  do il=il1,il2
    if (cszrow(il)>0. .and. nage==1) atau(il)=1.*ysphr
  end do
  do jk=1,ilev
    do il=il1,il2
      if (cszrow(il)>0.) then
        zxtp1so2=xrow(il,jk,jt)+zxte(il,jk,jt)*ztmst
        if (zxtp1so2<=zmin) then
          zso2=0.
        else
          ztk2=zk2*(th(il,jk)/300.)**(-3.3)
          zm=zrho0(il,jk)*znamair
          zhil=ztk2*zm/zk2i
          zexp=log10(zhil)
          zexp=1./(1.+zexp*zexp)
          ztk23b=ztk2*zm/(1.+zhil)*zk2f**zexp
          zso2=zxtp1so2*zrhxtoc(il,jk)*zzoh(il,jk)*ztk23b &
               *zdayl(il)
          zso2=zso2*zrhctox(il,jk)
          zso2=min(zso2,zxtp1so2*pqtmst)
          zxte(il,jk,jt)=zxte(il,jk,jt)-zso2
        end if
        sgpp(il,jk)=zso2
        !
        zxtp1dms=xrow(il,jk,idms)+ zxte(il,jk,idms)*ztmst
        if (zxtp1dms<=zmin) then
          zdms=0.
        else
          t=th(il,jk)
          !          ztk1=(t*exp(-234./t)+8.46e-10*exp(7230./t)+
          !     1         2.68e-10*exp(7810./t))/(1.04e+11*t+88.1*exp(7460./t))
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
          zdms=zxtp1dms*zrhxtoc(il,jk)*zzoh(il,jk)*(ztk1+ztk2) &
              *zdayl(il)
          zdms=zdms*zrhctox(il,jk)
          if (zdms > zxtp1dms*pqtmst) then
            scalf=zxtp1dms*pqtmst/zdms
            zdms=scalf*zdms
          end if
          zxte(il,jk,idms)=zxte(il,jk,idms)-zdms
          zxte(il,jk,jt)=zxte(il,jk,jt)+0.75*zdms
          sgpp(il,jk)=sgpp(il,jk)+0.25*zdms
        end if
        !
        fac=dshj(il,jk)*pressg(il)/grav
        dox4row(il)=dox4row(il)+fac*zso2
        doxdrow(il)=doxdrow(il)+fac*zdms
      end if
    end do
  end do
  !
  !     * night-time chemistry.
  !
  do il=il1,il2
    if (cszrow(il)<=0. .and. nage==1) atau(il)=24.*ysphr
  end do
  do jk=1,ilev
    do il=il1,il2
      if (cszrow(il)<=0.) then
        zxtp1dms=xrow(il,jk,idms)+ zxte(il,jk,idms)*ztmst
        if (zxtp1dms<=zmin) then
          zdms=0.
        else
          !
          !          *  dms+no3->so2+hno3+mo2+ch2o (jpl 2010)
          !
          !           ztk3=zk3*exp(520./th(il,jk))
          ztk3=1.9e-13*exp(530./th(il,jk))
          zdms=zxtp1dms*zrhxtoc(il,jk)*zzno3(il,jk)*ztk3
          zdms=zdms*zrhctox(il,jk)
          zdms=min(zdms,zxtp1dms*pqtmst)
          zxte(il,jk,idms)=zxte(il,jk,idms)-zdms
          zxte(il,jk,jt)=zxte(il,jk,jt)+zdms
          fac=dshj(il,jk)*pressg(il)/grav
          noxdrow(il)=noxdrow(il)+zdms*fac
        end if
      end if
    end do
  end do
  !
  !     * fraction of tracers in cloudy part of the grid cell.
  !
  do jt=1,ntrac
    do jk=1,ilev
      do il=il1,il2
        if (jt<iaind(1) .or. jt>iaind(ntracp) ) then
          xrow(il,jk,jt)=xrow(il,jk,jt)+zxte(il,jk,jt)*ztmst
          xrow(il,jk,jt)=max(xrow(il,jk,jt),zero)
        end if
      end do
    end do
  end do
  !
  return
end
