subroutine xtevolc4(xemis,pressg,dshj,zf, &
                          escvrow,ehcvrow,esevrow,ehevrow, &
                          iso2, &
                          ilg,il1,il2,ilev,ntrac,ztmst)
  !
  !     * jun 18/2013 - k.vonsalzen/ new version for gcm17+:
  !     *               m.lazare.    - add condition to set wgt=1. for
  !     *                              special case where hso2=lso2.
  !     *                            - add support for the pla option
  !     *                              "DOC" array, "IPAM" switch now passed.
  !     *                            - remove "EHCVROW" and "EHEVROW"
  !     *                              from if conditions.
  !     * apr 28/2012 - k.vonsalzen/ previous version xtevolc3 for gcm16:
  !     *               m.lazare.    - initialize lso2 and hso2 to
  !     *                              ilev instead of zero, to
  !     *                              avoid possible invalid
  !     *                              memory references.
  !     *                            - bugfix to include ratio of
  !     *                              molecular weights in
  !     *                              calculation of continuous
  !     *                              volcanic emissions.
  !     * apr 26/2010 - k.vonsalzen/ previous version xtevolc2 for gcm15i:
  !     *               m.lazare.    - zf passed in (calculated in
  !     *                              physics) rather than calculated
  !     *                              internally (no need to pass in
  !     *                              t or shbj).
  !     *                            - explosive volcanoes not controlled
  !     *                              by passed-in "IEXPLVOL" switch
  !     *                              rather a new logical :: internal
  !     *                              variable "VOLCEXP" is used
  !     *                              default "OFF") which can be
  !     *                              updated to be activated. we
  !     *                              do explosive volcanoes externally
  !     *                              to this routine generally now.
  !     *                            - emissions now stored into general
  !     *                              "EMIS" array, instead of updating
  !     *                              xrow at this point.
  !     *                            - bugfix to vertical loop 205 where
  !     *                              should start from "ILEV" and not
  !     *                              "LEV" (otherwise memory out of
  !     *                              bounds).
  !     *                            - more accurate calculation of "WGT".
  !     * feb 07,2009 - k.vonsalzen/ previous routine xtevolc for gcm15h:
  !     *               m.lazare:    - apply emissions from volcanoes.
  !     *                              this used to be in old xteaero.
  !     *               **note**:      we pass in and use integer :: switch
  !     *                              "IEXPLVOL" to control whether
  !     *                              explosive volcano code in this
  !     *                              routine is activated (iexplvol=0)
  !     *                              or is handled else where in the
  !     *                              code (iexplvol=1).
  !
  implicit none
  !
  !     * i/o fields.
  !
  integer, intent(in) :: ilg !<
  integer, intent(in) :: ilev !<
  integer, intent(in) :: ntrac !<
  integer, intent(in) :: iso2 !<
  integer, intent(in) :: il1 !<
  integer, intent(in) :: il2 !<
  real, intent(in)    :: ztmst !<
  real, intent(in)    :: dshj(ilg,ilev) !<
  real, intent(in)    :: pressg(ilg) !<
  real, intent(in)    , dimension(ilg,ilev) :: zf !<
  !
  real, intent(in)    :: escvrow(ilg) !<
  real, intent(in)    :: ehcvrow(ilg) !<
  real, intent(in)    :: esevrow(ilg) !<
  real, intent(in)    :: ehevrow(ilg) !<
  !
  real, intent(inout) , dimension(ilg,ilev,ntrac) :: xemis !<
  !
  !     * internal work fields.
  !
  integer, dimension(ilg) :: lso2 !<
  integer, dimension(ilg) :: hso2 !<
  !
  real, parameter :: wso2    = 64.059 !<
  real, parameter :: wh2so4  = 98.073 !<
  real, parameter :: wnh3    = 17.030 !<
  real, parameter :: wamsul  = wh2so4+2.*wnh3 !<
  real, parameter :: wrat    = wamsul/wso2 !<
  real, parameter :: grav    = 9.80616 !<
  !
  !       common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp,  rgoasq, cpres, rgasv, cpresv
  !
  !     *         local flag to control explosive climatological
  !     *         (non-transient) volcanoes.
  !
  logical :: volcexp !<
  data volcexp /.false./

  integer :: il !<
  integer :: l !<
  integer :: jt !<
  real :: elcv !<
  real :: eucv !<
  real :: fact !<
  real :: wgt !<
  real :: elev !<
  real :: euev !<
  !-------------------------------------------------------------------
  !
  !     * escv: continous volcanic emissions
  !
  do il=il1,il2
    lso2(il) = ilev
    hso2(il) = ilev
  end do
  !
  do l=ilev,1,-1
    do il=il1,il2
      if (zf(il,l) <= 0.67*ehcvrow(il))   lso2(il)=l
      if (zf(il,l) <= 1.00*ehcvrow(il))   hso2(il)=l
    end do
  end do
  !
  jt=iso2
  do l=1,ilev
    do il=il1,il2
      if (escvrow(il)>0.) then
        elcv=0.67*ehcvrow(il)
        eucv=1.00*ehcvrow(il)
        fact = ztmst*grav/(dshj(il,l)*pressg(il))
        if (l==hso2(il) .and. l==lso2(il)) then
          wgt=1.
        else if (l==hso2(il)) then
          wgt=(eucv-zf(il,l))/(eucv-elcv)
        else if (l>hso2(il).and.l<lso2(il)) then
          wgt=(zf(il,l-1)-zf(il,l))/(eucv-elcv)
        else if (l==lso2(il)) then
          wgt=(zf(il,l-1)-elcv)/(eucv-elcv)
        else
          wgt=0.
        end if
        xemis(il,l,jt)=xemis(il,l,jt)+wgt*escvrow(il)*fact*32.064/64.059
      end if
    end do
  end do
  !
  !     * esev: eruptive volcanic emissions
  !     * note ! these are only done if the local switch "VOLCEXP" is .true.
  !
  if (volcexp) then
    do il=il1,il2
      lso2(il) = ilev
      hso2(il) = ilev
    end do
    !
    do l=ilev,1,-1
      do il=il1,il2
        if (zf(il,l) <= ehevrow(il)+500. )   lso2(il)=l
        if (zf(il,l) <= ehevrow(il)+1500.)   hso2(il)=l
      end do
    end do
    !
    do l=1,ilev
      do il=il1,il2
        if (esevrow(il)>0.) then
          elev=ehevrow(il)+500.
          euev=ehevrow(il)+1500.
          fact = ztmst*grav/(dshj(il,l)*pressg(il))
          if (l==hso2(il) .and. l==lso2(il)) then
            wgt=1.
          else if (l==hso2(il)) then
            wgt=(euev-zf(il,l))/(euev-elev)
          else if (l>hso2(il).and.l<lso2(il)) then
            wgt=(zf(il,l-1)-zf(il,l))/(euev-elev)
          else if (l==lso2(il)) then
            wgt=(zf(il,l-1)-elev)/(euev-elev)
          else
            wgt=0.
          end if
          xemis(il,l,jt)=xemis(il,l,jt)+wgt*esevrow(il)*fact*32.064/64.059
        end if
      end do
    end do
  end if
  !
  return
end
