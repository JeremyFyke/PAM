!>    \file
!>    \brief Aerosol concentration
!!
!!    @authors K. von Salzen
!
!-----------------------------------------------------------------------
subroutine trconc (coacnc,cbccnc,cascnc,cno3cnc,cnh4cnc,cmdcnc,csscnc,xrow,rhoa, &
                         ntrac,iaindt,il1,il2,ilg,ilev,msg)
  !
  use sdparm, only : iexbc,iexmd,iexoc,iexso4,iexno3,iexnh4,iexss, &
                         iinbc,iinmd,iinoc,iinso4,iinnh4,iinno3,iinss, &
                         isextbc,isextmd,isextoc,isextso4,isextno3,isextnh4,isextss, &
                         isintbc,isintmd,isintoc,isintso4,isintno3,isintnh4,isintss, &
                         kintbc,kintmd,kintoc,kintso4,kintno3,kintnh4,kintss,sextf,sintf
  !
  implicit none
  !
  integer, intent(in) :: il1 !< Start index of first horizontal grid cell
  integer, intent(in) :: il2 !< Index of last horizontal grid cell
  integer, intent(in) :: ilg !< Horizontal (lat/lon) grid cell index
  integer, intent(in) :: ilev !< Number of vertical grid cells
  integer, intent(in) :: msg !< Array dimension for PLA aerosol calculations
  integer, intent(in) :: ntrac !< Number of tracers
  integer, intent(in) :: iaindt !< Index of the first PAM aerosol tracer, in the model's tracers list
  real, intent(in), dimension(ilg,ilev) :: rhoa !< Air density \f$[kg/m^3]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Grid-cell mean tracer mass mixing ratio \f$[kg/kg]\f$
  real, intent(out), dimension(ilg,ilev) :: coacnc !< Mass concentration of organic aerosol in air \f$[kg/m^3]\f$
  real, intent(out), dimension(ilg,ilev) :: cbccnc !< Mass concentration of black carbon in air \f$[kg/m^3]\f$
  real, intent(out), dimension(ilg,ilev) :: cascnc !< Mass concentration of sulfate in air \f$[kg/m^3]\f$
  real, intent(out), dimension(ilg,ilev) :: cno3cnc !< Mass concentration of nitrate in air \f$[kg/m^3]\f$
  real, intent(out), dimension(ilg,ilev) :: cnh4cnc !< Mass concentration of ammonium in air \f$[kg/m^3]\f$
  real, intent(out), dimension(ilg,ilev) :: cmdcnc !< Mass concentration of mineral dust in air \f$[kg/m^3]\f$
  real, intent(out), dimension(ilg,ilev) :: csscnc !< Mass concentration of sea salt in air \f$[kg/m^3]\f$
  !
  !     internal work variables
  !
  integer :: is !<
  integer :: il !<
  integer :: l !<
  integer :: ist !<
  integer :: kx !<
  integer :: isx !<
  integer :: imlex !<
  integer :: imlin !<

  !
  !     * initialization.
  !
  coacnc=0.
  cbccnc=0.
  cascnc=0.
  cno3cnc=0.
  cnh4cnc=0.
  cmdcnc=0.
  csscnc=0.
  !
  !     organic carbon concentration.
  !
  if (isextoc > 0) then
    do isx=1,isextoc
      is=iexoc(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          coacnc(il,l)=coacnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintoc > 0) then
    do isx=1,isintoc
      is=iinoc(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintoc) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              coacnc(il,l)=coacnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     black carbon concentration.
  !
  if (isextbc > 0) then
    do isx=1,isextbc
      is=iexbc(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          cbccnc(il,l)=cbccnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintbc > 0) then
    do isx=1,isintbc
      is=iinbc(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintbc) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              cbccnc(il,l)=cbccnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     sulfate concentration.
  !
  if (isextso4 > 0) then
    do isx=1,isextso4
      is=iexso4(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          cascnc(il,l)=cascnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintso4 > 0) then
    do isx=1,isintso4
      is=iinso4(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintso4) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              cascnc(il,l)=cascnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     nitrate concentration.
  !
  if (isextno3 > 0) then
    do isx=1,isextno3
      is=iexno3(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          cno3cnc(il,l)=cno3cnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintno3 > 0) then
    do isx=1,isintno3
      is=iinno3(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintno3) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              cno3cnc(il,l)=cno3cnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     ammonium concentration.
  !
  if (isextnh4 > 0) then
    do isx=1,isextnh4
      is=iexnh4(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          cnh4cnc(il,l)=cnh4cnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintnh4 > 0) then
    do isx=1,isintnh4
      is=iinnh4(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintnh4) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              cnh4cnc(il,l)=cnh4cnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     mineral dust concentration.
  !
  if (isextmd > 0) then
    do isx=1,isextmd
      is=iexmd(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          cmdcnc(il,l)=cmdcnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintmd > 0) then
    do isx=1,isintmd
      is=iinmd(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintmd) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              cmdcnc(il,l)=cmdcnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     sea salt concentration.
  !
  if (isextss > 0) then
    do isx=1,isextss
      is=iexss(isx)
      imlex=iaindt + sextf%isaer(is)%ism - 1
      do il=il1,il2
        do l=msg+1,ilev
          csscnc(il,l)=csscnc(il,l)+xrow(il,l,imlex)
        end do
      end do
    end do
  end if
  if (isintss > 0) then
    do isx=1,isintss
      is=iinss(isx)
      do ist=1,sintf%isaer(is)%itypt
        kx=sintf%isaer(is)%ityp(ist)
        if (kx == kintss) then
          imlin=iaindt + sintf%isaer(is)%ism(ist) - 1
          do il=il1,il2
            do l=msg+1,ilev
              csscnc(il,l)=csscnc(il,l)+xrow(il,l,imlin)
            end do
          end do
        end if
      end do
    end do
  end if
  !
  !     convert units from mass mixing ratios to concentrations.
  !
  coacnc=coacnc*rhoa
  cbccnc=cbccnc*rhoa
  cascnc=cascnc*rhoa
  cmdcnc=cmdcnc*rhoa
  csscnc=csscnc*rhoa
  !
end subroutine trconc
