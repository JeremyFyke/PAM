module runinfo
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     basic information about experiment and air properies.
  !
  !     history:
  !     --------
  !     * sep 19/2008 - k.vonsalzen   add mutli level info
  !     * aug 11/2006 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  !-----------------------------------------------------------------------
  !     * general model information (name, levels, time step).
  !
  integer, parameter :: imaxl=50 !<
  type mprp
    character(len=imaxl) :: runname !<
    real :: nugalt !<
    real :: nugvd !<
    real :: taux !<
    real :: taut !<
    real :: tauq !<
    real :: taum !<
    real :: cdn !<
    real :: cdnn !<
    real :: zref !<
    integer :: pltfq !<
    integer :: trax !<
    integer :: trat !<
    integer :: traq !<
    integer :: trup !<
    integer :: case !<
    end type mprp
    type(mprp) :: modl
    namelist /modnml/ modl
    !
  end module runinfo

#ifndef GM_PAM
!       module sdphys
! !-----------------------------------------------------------------------
! !     purpose:
! !     --------
! !     basic phyiscal constants.
! !
! !     history:
! !     --------
! !     * aug 10/2006 - k.vonsalzen   new.
! !
! !-----------------------------------------------------------------------
! !
!       implicit real (a-h,o-z), integer (i-n)
! !
! !     * basic physical constants.
! !
!       real, parameter :: rhoh2o = 1.e+03         ! density of water (kg/m3)
!       real, parameter :: wh2o   = 18.015e-03     ! molecular weight of h2o (kg/mol)
!       real, parameter :: wa     = 28.97e-03      ! molecular weight of air (kg/mol)
!       real, parameter :: rgasm  = 8.31441        ! molar gas constant (j/mol/k)
!       real, parameter :: rgas   = 287.04         ! gas constant of dry air (j/kg/k)
!       real, parameter :: rgocp  = 2./7.
!       real, parameter :: cpres  = rgas/rgocp     ! heat capacity at constant pressure
!                                                  ! for dry air (j/kg/k)
!       real, parameter :: eps1   = 0.622          ! ratio of gas constant for dry
!                                                  ! air over gas constant for vapour
!       real, parameter :: grav   = 9.80616        ! gravitational contstant (m/s2)
!       real, parameter :: rl     = 2.501e+06      ! latent heat of vapourization (j/kg)
! !
! !     * fitting parameters for calculation of water vapour saturation
! !     * mixing ratio.
! !
!       real, parameter :: rw1    = 53.67957
!       real, parameter :: rw2    = -6743.769
!       real, parameter :: rw3    = -4.8451
!       real, parameter :: ri1    = 23.33086
!       real, parameter :: ri2    = -6111.72784
!       real, parameter :: ri3    = 0.15215
! !
!       real, parameter :: ppa    = 21.656
!       real, parameter :: ppb    = 5418.
! !
!       end module sdphys


      module iodat
!
      use fpdef
!
      implicit real (a-h,o-z),integer (i-n)
!
integer, parameter :: imaxl=100 ! maximum length of variable long names
integer, parameter :: itot=1000 ! maximum number of fields per file
integer, parameter :: ismx=20 ! maximum number of dimensions for io fields
!
integer, parameter :: inax=-9 !<
real(r4), parameter :: ynax=-9999. !<
real(r4), parameter :: ysmallx=1.e-20 !<
integer, dimension(ismx) :: idima !<
character(len=imaxl) :: cna !<
character(len=imaxl) :: ctmp !<
      type modprpv
real, allocatable, dimension(:,:,:,:) :: fld4d !<
real, allocatable, dimension(:,:,:) :: fld3d !<
real, allocatable, dimension(:,:) :: fld2d !<
real, allocatable, dimension(:) :: fld1d !<
real :: fld0d !<
      end type modprpv
      type(modprpv), dimension(itot) :: ivarv,ovarv,rvarv
      type modprp
character(len=imaxl) :: name !<
character(len=imaxl) :: lname !<
character(len=imaxl) :: units !<
character(len=imaxl), dimension(ismx) :: dim !<
      end type modprp
      type(modprp), dimension(itot) :: ivar,ovar,rvar
      namelist /ivarnml/ ivar
      namelist /ovarnml/ ovar
      namelist /rvarnml/ rvar
!
integer :: ndim !<
      type dimprp
character(len=imaxl) :: name !<
character(len=imaxl) :: lname !<
character(len=imaxl) :: units !<
integer :: size !<
integer :: flgi !<
integer :: flgo !<
integer :: flgrs !<
integer :: flgx !<
real, allocatable, dimension(:) :: val !<
      end type dimprp
      type(dimprp), allocatable, dimension(:) :: dim,dimt
!
      end module iodat


      module iodatif
!
      interface
        subroutine w1ddim(cname,avar,idim1,j1,j2)
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
        end subroutine w1ddim
!
        subroutine w1dfld(cname,avar,idim1,j1,j2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
        end subroutine w1dfld
!
        subroutine w2dfld(cname,avar,idim1,idim2,j1,j2,k1,k2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
        end subroutine w2dfld
!
        subroutine w3dfld(cname,avar,idim1,idim2,idim3, &
                          j1,j2,k1,k2,l1,l2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
        end subroutine w3dfld
!
        subroutine w4dfld(cname,avar,idim1,idim2,idim3,idim4, &
                          j1,j2,k1,k2,l1,l2,m1,m2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
        end subroutine w4dfld
!
        subroutine w1dfldrs(cname,avar,idim1,j1,j2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
        end subroutine w1dfldrs
!
        subroutine w2dfldrs(cname,avar,idim1,idim2,j1,j2,k1,k2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
        end subroutine w2dfldrs
!
        subroutine w3dfldrs(cname,avar,idim1,idim2,idim3, &
                            j1,j2,k1,k2,l1,l2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
        end subroutine w3dfldrs
!
        subroutine w4dfldrs(cname,avar,idim1,idim2,idim3,idim4, &
                            j1,j2,k1,k2,l1,l2,m1,m2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
        end subroutine w4dfldrs
!
        subroutine r1dfld(cname,avar,idim1,j1,j2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
        end subroutine r1dfld
!
        subroutine r2dfld(cname,avar,idim1,idim2,j1,j2,k1,k2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
        end subroutine r2dfld
!
        subroutine r3dfld(cname,avar,idim1,idim2,idim3, &
                          j1,j2,k1,k2,l1,l2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
        end subroutine r3dfld
!
        subroutine r4dfld(cname,avar,idim1,idim2,idim3,idim4, &
                          j1,j2,k1,k2,l1,l2,m1,m2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
        end subroutine r4dfld
!
        subroutine r1dfldrs(cname,avar,idim1,j1,j2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
        end subroutine r1dfldrs
!
        subroutine r2dfldrs(cname,avar,idim1,idim2,j1,j2,k1,k2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
        end subroutine r2dfldrs
!
        subroutine r3dfldrs(cname,avar,idim1,idim2,idim3, &
                            j1,j2,k1,k2,l1,l2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
        end subroutine r3dfldrs
!
        subroutine r4dfldrs(cname,avar,idim1,idim2,idim3,idim4, &
                            j1,j2,k1,k2,l1,l2,m1,m2)
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
        end subroutine r4dfldrs
      end interface
!
      end module iodatif


      subroutine rdncdima(file1,file2,ilev,ilev1,itime,irddr,ntrac, kextt,kintt,isaintt,nrmfld,isdust,ktime1)
!
      use iodat
      use netcdf
!
      implicit none
!
character(len=*), intent(in) :: file1 !<
character(len=*), intent(in) :: file2 !<
integer, intent(out) :: ilev !<
integer, intent(out) :: ilev1 !<
integer, intent(out) :: itime !<
integer, intent(out) :: irddr !<
integer, intent(out) :: ntrac !<
integer, intent(out) :: kextt !<
integer, intent(out) :: kintt !<
integer, intent(out) :: isaintt !<
integer, intent(out) :: nrmfld !<
integer, intent(out) :: isdust !<
logical, intent(in) :: ktime1 !<
integer, parameter :: nfil=2 !<
integer, dimension(nfil) :: ncid !<
integer :: status !<
integer :: nd !<
integer :: nf !<
integer :: i !<
integer, dimension(:), allocatable :: lvl_dimid !<

      print *, 'RDNCDIMA. Open files:', trim(file1), '   ', trim(file2)
!
!     * initialization of field dimensions.
!
      ilev=inax
      ilev1=inax
      itime=inax
      irddr=inax
      ntrac=inax
      kextt=inax
      kintt=inax
      isaintt=inax
      nrmfld=inax
      isdust=inax
!
!     * open netcdf files with input and restart data.
!
      status=nf90_open(trim(file1)//'.nc', nf90_nowrite, ncid(1))
      if (status /= nf90_noerr) call xit('RDNCDIM',-1)
      status=nf90_open(trim(file2)//'.nc', nf90_nowrite, ncid(2))
      if (status /= nf90_noerr) call xit('RDNCDIM',-2)
!
!     * define 10 netcdf dimension names. an additional time dimension
!     * may be generated to support output fields, if necessary.
!
      ndim=10
      if (ktime1) ndim=ndim+1
!
!     * initialization.
!
      allocate(dim(ndim))
      do nd=1,ndim
      do i=1,imaxl
        dim(nd)%name(i:i)=' '
      end do
      end do
!
!     * dimension names.
!
      dim(1)%name(1:10)='level     '
      dim(2)%name(1:10)='level1    '
      dim(3)%name(1:10)='time      '
      dim(4)%name(1:10)='raddry    '
      dim(5)%name(1:10)='ntrac     '
      dim(6)%name(1:10)='kextt     '
      dim(7)%name(1:10)='kintt     '
      dim(8)%name(1:10)='isaintt   '
      dim(9)%name(1:10)='nrmfld    '
      dim(10)%name(1:10)='isdust    '
!
!     * extra time dimension for output.
!
      if (ktime1) dim(ndim)%name(1:10)='time1     '
!
!     * initializations.
!
      allocate(lvl_dimid(ndim))
      dim(:)%flgi=0
      dim(:)%flgo=0
      dim(:)%flgrs=0
      dim(:)%flgx=0
!
!     * read the dimensions and coordinates from the files.
!
      do nf=1,nfil
      do nd=1,ndim
        if (dim(nd)%flgx==0) then
          status=nf90_inq_dimid(ncid(nf), trim(dim(nd)%name), lvl_dimid(nd))
          if (status == nf90_noerr) then
            dim(nd)%flgx=1
            status=nf90_inquire_dimension(ncid(nf), lvl_dimid(nd), len=dim(nd)%size)
            status=nf90_get_att  (ncid(nf), lvl_dimid(nd), "units", dim(nd)%units)
            status=nf90_get_att  (ncid(nf), lvl_dimid(nd), "long_name", dim(nd)%lname)
            status=nf90_inq_varid(ncid(nf), trim(dim(nd)%name), lvl_dimid(nd))
            allocate(dim(nd)%val(dim(nd)%size))
            status=nf90_get_var  (ncid(nf), lvl_dimid(nd), dim(nd)%val)
!
!           * associate dimensions in model with netcdf dimensions.
!
            select case (nd)
              case (1)
                ilev =dim(nd)%size
              case (2)
                ilev1=dim(nd)%size
              case (3)
                itime=dim(nd)%size
              case (4)
                irddr=dim(nd)%size
              case (5)
                ntrac=dim(nd)%size
              case (6)
                kextt=dim(nd)%size
              case (7)
                kintt=dim(nd)%size
              case (8)
                isaintt=dim(nd)%size
              case (9)
                nrmfld=dim(nd)%size
              case (10)
                isdust=dim(nd)%size
            end select
            print '(a,i3,a,a8,a,i3)', 'RDNCDIMA. nd:', nd, '  dimname:',dim(nd)%name,'  dimsize:', dim(nd)%size
          end if
        end if
      end do
      end do
      do nd=1,ndim
        if (dim(nd)%flgx==0) then
          print *,'COULD NOT FIND DIMENSION ', trim(dim(nd)%name), ' IN INPUT FILES'
        end if
      end do
!
      end subroutine rdncdima


      subroutine setncdim(nstpo,idim)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
!     * define netcdf dimensions and associate with dimensions
!     * in the model.
!
      print*,'SETTING DIMENSION ',trim(dim(idim)%name)
      dim(idim)%lname(1:12)='Output time '
      dim(idim)%units(1:12)='s           '
      dim(idim)%size=nstpo
      allocate(dim(idim)%val(dim(idim)%size))
!
      end subroutine setncdim


      subroutine initio(ktime1)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
logical, intent(in) :: ktime1 !<
!
!     * initializations.
!
      do it=1,imaxl
        cna(it:it) = '*'
      end do
      do it=1,itot
        ivar(it)%name=cna
        ivar(it)%lname=cna
        ivar(it)%units=cna
        ivar(it)%dim=cna
        ivarv(it)%fld0d=-ynax
      end do
      do it=1,itot
        ovar(it)%name=cna
        ovar(it)%lname=cna
        ovar(it)%units=cna
        ovar(it)%dim=cna
        ovarv(it)%fld0d=-ynax
      end do
      do it=1,itot
        rvar(it)%name=cna
        rvar(it)%lname=cna
        rvar(it)%units=cna
        rvar(it)%dim=cna
        rvarv(it)%fld0d=-ynax
      end do
!
!     * open and read namelists.
!
      open(10,file='INPUT')
      open(20,file='OUTPUT')
      open(30,file='RESTART')
      read(10,nml=ivarnml)
      read(20,nml=ovarnml)
      read(30,nml=rvarnml)
!
!     * save dimensions and allocate memory for i/o arrays.
!
      do it=1,itot
        if (ivar(it)%name /= cna) then
          if ( .not.(ivar(it)%lname /= cna &
               .and. ivar(it)%units /= cna) ) then
            print*,'MISSING LNAME OR UNITS FOR INPUT VARIABLE ', &
                    trim(ivar(it)%name)
            call xit('INITIO',-1)
          end if
          do itx=1,it-1
            if (trim(ivar(it)%name) == trim(ivar(itx)%name) ) then
              print*,'MULTIPLE OCCURRENCES OF INPUT VARIABLE ', &
                      trim(ivar(it)%name)
              call xit('INITIO',-2)
            end if
          end do
          idim=0
          do is=1,ismx
            ctmp=ivar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              ichk=0
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dim(nd)%flgi=1
                  idima(idim)=dim(nd)%size
                  if (dim(nd)%size == inax) then
                    print*,'DIMENSION ',trim(dim(nd)%name),' UNDEFINED'
                    call xit ('INITIO',-3)
                  end if
                  ichk=1
                end if
              end do
              if (ichk == 0) then
                print*,'INCORRECT DIMENSION FOR INPUT VARIABLE ', &
                       trim(ivar(it)%name)
                call xit('INITIO',-4)
              end if
            end if
          end do
          if (idim == 0) then
            ivarv(it)%fld0d=ynax
          else if (idim == 1) then
            allocate(ivarv(it)%fld1d(idima(1)))
            ivarv(it)%fld1d(:)=ynax
          else if (idim == 2) then
            allocate(ivarv(it)%fld2d(idima(1),idima(2)))
            ivarv(it)%fld2d(:,:)=ynax
          else if (idim == 3) then
            allocate(ivarv(it)%fld3d(idima(1),idima(2),idima(3)))
            ivarv(it)%fld3d(:,:,:)=ynax
          else if (idim == 4) then
            allocate(ivarv(it)%fld4d(idima(1),idima(2),idima(3), &
                                                            idima(4)))
            ivarv(it)%fld4d(:,:,:,:)=ynax
          else
            call xit('INITIO',-5)
          end if
        end if
      end do
      do it=1,itot
        if (ovar(it)%name /= cna) then
          if ( .not.(ovar(it)%lname /= cna &
               .and. ovar(it)%units /= cna) ) then
            print*,'MISSING LNAME OR UNITS FOR OUTPUT VARIABLE ', &
                    trim(ovar(it)%name)
            call xit('INITIO',-6)
          end if
          do itx=1,it-1
            if (trim(ovar(it)%name) == trim(ovar(itx)%name) ) then
              print*,'MULTIPLE OCCURRENCES OF OUTPUT VARIABLE ', &
                      trim(ovar(it)%name)
              call xit('INITIO',-7)
            end if
          end do
          idim=0
          do is=1,ismx
            ctmp=ovar(it)%dim(is)
            if (ktime1 .and. trim(ctmp) == 'time' ) then
              ovar(it)%dim(is)='time1'
              ctmp=ovar(it)%dim(is)
            end if
            if (ctmp /= cna) then
              idim=idim+1
              ichk=0
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dim(nd)%flgo=1
                  idima(idim)=dim(nd)%size
                  if (dim(nd)%size == inax) then
                    print*,'DIMENSION ',trim(dim(nd)%name),' UNDEFINED'
                    call xit ('INITIO',-8)
                  end if
                  ichk=1
                end if
              end do
              if (ichk == 0) then
                print*,'INCORRECT DIMENSION FOR OUTPUT VARIABLE ', &
                       trim(ovar(it)%name)
                call xit('INITIO',-9)
              end if
            end if
          end do
          if (idim == 0) then
            ovarv(it)%fld0d=ynax
          else if (idim == 1) then
            allocate(ovarv(it)%fld1d(idima(1)))
            ovarv(it)%fld1d(:)=ynax
          else if (idim == 2) then
            allocate(ovarv(it)%fld2d(idima(1),idima(2)))
            ovarv(it)%fld2d(:,:)=ynax
          else if (idim == 3) then
            allocate(ovarv(it)%fld3d(idima(1),idima(2),idima(3)))
            ovarv(it)%fld3d(:,:,:)=ynax
          else if (idim == 4) then
            allocate(ovarv(it)%fld4d(idima(1),idima(2),idima(3), &
                                                            idima(4)))
            ovarv(it)%fld4d(:,:,:,:)=ynax
          else
            call xit('INITIO',-10)
          end if
        end if
      end do
      do it=1,itot
        if (rvar(it)%name /= cna) then
          if ( .not.(rvar(it)%lname /= cna &
               .and. rvar(it)%units /= cna) ) then
            print*,'MISSING LNAME OR UNITS FOR RESTART VARIABLE ', &
                    trim(rvar(it)%name)
            call xit('INITIO',-11)
          end if
          do itx=1,it-1
            if (trim(rvar(it)%name) == trim(rvar(itx)%name) ) then
              print*,'MULTIPLE OCCURRENCES OF RESTART VARIABLE ', &
                      trim(rvar(it)%name)
              call xit('INITIO',-12)
            end if
          end do
          idim=0
          do is=1,ismx
            ctmp=rvar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              ichk=0
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dim(nd)%flgrs=1
                  idima(idim)=dim(nd)%size
                  if (dim(nd)%size == inax) then
                    print*,'DIMENSION ',trim(dim(nd)%name),' UNDEFINED'
                    call xit ('INITIO',-13)
                  end if
                  ichk=1
                end if
              end do
              if (ichk == 0) then
                print*,'INCORRECT DIMENSION FOR RESTART VARIABLE ', &
                       trim(rvar(it)%name)
                call xit('INITIO',-14)
              end if
            end if
          end do
          if (idim == 0) then
            rvarv(it)%fld0d=ynax
          else if (idim == 1) then
            allocate(rvarv(it)%fld1d(idima(1)))
            rvarv(it)%fld1d(:)=ynax
          else if (idim == 2) then
            allocate(rvarv(it)%fld2d(idima(1),idima(2)))
            rvarv(it)%fld2d(:,:)=ynax
          else if (idim == 3) then
            allocate(rvarv(it)%fld3d(idima(1),idima(2),idima(3)))
            rvarv(it)%fld3d(:,:,:)=ynax
          else if (idim == 4) then
            allocate(rvarv(it)%fld4d(idima(1),idima(2),idima(3), &
                                                             idima(4)))
            rvarv(it)%fld4d(:,:,:,:)=ynax
          else
            call xit('INITIO',-15)
          end if
        end if
      end do
!
!     * close input files.
!
      close(10)
      close(11)
      close(12)
!
      end subroutine initio


      subroutine w1ddim(cname,avar,idim1,j1,j2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer :: j1t !<
integer :: j2t !<
integer, dimension(1) :: ishape !<
!
      if (present(j1) .and. present(j2) ) then
        if (j1 < 1 .or. j2 > idim1) call xit('W1DDIM',-1)
        j1t=j1
        j2t=j2
      else
        j1t=1
        j2t=idim1
      end if
!
      ichck=0
      do it=1,ndim
        if (allocated(dim(it)%val) &
              .and. trim(dim(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(dim(it)%val)
          if (ishape(1) == idim1) then
            dim(it)%val(j1t:j2t)=avar(j1t:j2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W1DDIM',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO DIMENSION ',trim(cname),' IN LIST OF DIMENSIONS'
        call xit('W1DDIM',-3)
      end if
!
      end subroutine w1ddim


      subroutine w0dfld(cname,avar)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real :: avar !<
!
      ichck=0
      do it=1,itot
        if (abs(ovarv(it)%fld0d+ynax) > ysmallx &
              .and. trim(ovar(it)%name) == trim(cname) ) then
          ichck=1
          ovarv(it)%fld0d=avar
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('W0DFLD',-1)
      end if
!
      end subroutine w0dfld


      subroutine w1dfld(cname,avar,idim1,j1,j2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer :: j1t !<
integer :: j2t !<
integer, dimension(1) :: ishape !<
!
      if (present(j1) .and. present(j2) ) then
        if (j1 < 1 .or. j2 > idim1) call xit('W1DFLD',-1)
        j1t=j1
        j2t=j2
      else
        j1t=1
        j2t=idim1
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ovarv(it)%fld1d) &
              .and. trim(ovar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ovarv(it)%fld1d)
          if (ishape(1) == idim1) then
            ovarv(it)%fld1d(j1t:j2t)=avar(j1t:j2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W1DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('W1DFLD',-3)
      end if
!
      end subroutine w1dfld


      subroutine w2dfld(cname,avar,idim1,idim2,j1,j2,k1,k2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer, dimension(2) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) ) then
        if (j1 < 1 .or. k1 < 1 .or. j2 > idim1 .or. k2 > idim2) &
           call xit('W2DFLD',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ovarv(it)%fld2d) &
              .and. trim(ovar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ovarv(it)%fld2d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2) then
            ovarv(it)%fld2d(j1t:j2t,k1t:k2t)=avar(j1t:j2t,k1t:k2t)
          else if (ishape(1) == idim2 .and. ishape(2) == idim1) then
            do i1=k1t,k2t
            do i2=j1t,j2t
              ovarv(it)%fld2d(i1,i2)=avar(i2,i1)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W2DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('W2DFLD',-3)
      end if
!
      end subroutine w2dfld


      subroutine w3dfld(cname,avar,idim1,idim2,idim3, &
                        j1,j2,k1,k2,l1,l2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3) :: avar !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer, dimension(3) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3) &
           call xit('W3DFLD',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ovarv(it)%fld3d) &
              .and. trim(ovar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ovarv(it)%fld3d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3) then
            ovarv(it)%fld3d(j1t:j2t,k1t:k2t,l1t:l2t)= &
                       avar(j1t:j2t,k1t:k2t,l1t:l2t)
          else if (ishape(1) == idim1 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim2) then
            do i2=k1t,k2t
            do i3=l1t,l2t
              ovarv(it)%fld3d(j1t:j2t,i3,i2)=avar(j1t:j2t,i2,i3)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim3) then
            do i1=j1t,j2t
            do i2=k1t,k2t
              ovarv(it)%fld3d(i2,i1,l1t:l2t)=avar(i1,i2,l1t:l2t)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              ovarv(it)%fld3d(i2,i3,i1)=avar(i1,i2,i3)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim2) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              ovarv(it)%fld3d(i3,i1,i2)=avar(i1,i2,i3)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i3=l1t,l2t
              ovarv(it)%fld3d(i3,k1t:k2t,i1)=avar(i1,k1t:k2t,i3)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W3DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('W3DFLD',-3)
      end if
!
      end subroutine w3dfld


      subroutine w4dfld(cname,avar,idim1,idim2,idim3,idim4, &
                        j1,j2,k1,k2,l1,l2,m1,m2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer :: m1t !<
integer :: m2t !<
integer, dimension(4) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) &
           .and. present(m1) .and. present(m2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 .or. m1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3 &
             .or. m2 > idim4) &
           call xit('W4DFLD',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
        m1t=m1
        m2t=m2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
        m1t=1
        m2t=idim4
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ovarv(it)%fld4d) &
              .and. trim(ovar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ovarv(it)%fld4d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3 .and. ishape(4) == idim4) then
            ovarv(it)%fld4d(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)= &
                       avar(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W4DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('W4DFLD',-3)
      end if
!
      end subroutine w4dfld


      subroutine w0dfldrs(cname,avar)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in) :: avar !<
!
      ichck=0
      do it=1,itot
        if (abs(rvarv(it)%fld0d+ynax) > ysmallx &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
          rvarv(it)%fld0d=avar
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('W0DFLDRS',-1)
      end if
!
      end subroutine w0dfldrs


      subroutine w1dfldrs(cname,avar,idim1,j1,j2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer :: j1t !<
integer :: j2t !<
integer, dimension(1) :: ishape !<
!
      if (present(j1) .and. present(j2) ) then
        if (j1 < 1 .or. j2 > idim1) call xit('W1DFLDRS',-1)
        j1t=j1
        j2t=j2
      else
        j1t=1
        j2t=idim1
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld1d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld1d)
          if (ishape(1) == idim1) then
            rvarv(it)%fld1d(j1t:j2t)=avar(j1t:j2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W1DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('W1DFLDRS',-3)
      end if
!
      end subroutine w1dfldrs


      subroutine w2dfldrs(cname,avar,idim1,idim2,j1,j2,k1,k2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer, dimension(2) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) ) then
        if (j1 < 1 .or. k1 < 1 .or. j2 > idim1 .or. k2 > idim2) &
           call xit('W2DFLDRS',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld2d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld2d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2) then
            rvarv(it)%fld2d(j1t:j2t,k1t:k2t)=avar(j1t:j2t,k1t:k2t)
          else if (ishape(1) == idim2 .and. ishape(2) == idim1) then
            do i1=k1t,k2t
            do i2=j1t,j2t
              rvarv(it)%fld2d(i1,i2)=avar(i2,i1)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W2DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('W2DFLDRS',-3)
      end if
!
      end subroutine w2dfldrs


      subroutine w3dfldrs(cname,avar,idim1,idim2,idim3, &
                          j1,j2,k1,k2,l1,l2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer, dimension(3) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3) &
           call xit('W3DFLDRS',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld3d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld3d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3) then
            rvarv(it)%fld3d(j1t:j2t,k1t:k2t,l1t:l2t)= &
                        avar(j1t:j2t,k1t:k2t,l1t:l2t)
          else if (ishape(1) == idim1 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim2) then
            do i2=k1t,k2t
            do i3=l1t,l2t
              rvarv(it)%fld3d(j1t:j2t,i3,i2)=avar(j1t:j2t,i2,i3)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim3) then
            do i1=j1t,j2t
            do i2=k1t,k2t
              rvarv(it)%fld3d(i2,i1,l1t:l2t)=avar(i1,i2,l1t:l2t)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              rvarv(it)%fld3d(i2,i3,i1)=avar(i1,i2,i3)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim2) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              rvarv(it)%fld3d(i3,i1,i2)=avar(i1,i2,i3)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i3=l1t,l2t
              rvarv(it)%fld3d(i3,k1t:k2t,i1)=avar(i1,k1t:k2t,i3)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W3DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('W3DFLDRS',-3)
      end if
!
      end subroutine w3dfldrs


      subroutine w4dfldrs(cname,avar,idim1,idim2,idim3,idim4, &
                          j1,j2,k1,k2,l1,l2,m1,m2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(in), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer :: m1t !<
integer :: m2t !<
integer, dimension(4) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) &
           .and. present(m1) .and. present(m2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 .or. m1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3 &
             .or. m2 > idim4) &
           call xit('W4DFLDRS',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
        m1t=m1
        m2t=m2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
        m1t=1
        m2t=idim4
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld4d) .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld4d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 .and. ishape(3) == idim3 .and. ishape(4) == idim4) then
            rvarv(it)%fld4d(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t) = avar(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('W4DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('W4DFLDRS',-3)
      end if
!
      end subroutine w4dfldrs


      subroutine r0dfld(cname,avar)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real :: avar !<
!
      ichck=0
      do it=1,itot
        if (abs(ivarv(it)%fld0d+ynax) > ysmallx .and. trim(ivar(it)%name) == trim(cname) ) then
          ichck=1
          avar=ivarv(it)%fld0d
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('R0DFLD',-1)
      end if
!
      print *, 'R0DFLD: ', cname, avar

      end subroutine r0dfld


      subroutine r1dfld(cname,avar,idim1,j1,j2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer :: j1t !<
integer :: j2t !<
integer, dimension(1) :: ishape !<
!
      if (present(j1) .and. present(j2) ) then
        if (j1 < 1 .or. j2 > idim1) call xit('R1DFLD',-1)
        j1t=j1
        j2t=j2
      else
        j1t=1
        j2t=idim1
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ivarv(it)%fld1d) .and. trim(ivar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ivarv(it)%fld1d)
          if (ishape(1) == idim1) then
            avar(j1t:j2t)=ivarv(it)%fld1d(j1t:j2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R1DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('R1DFLD',-3)
      end if
!
      print '("R1DFLD: ", a10, "   [",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME,IDIM1,J1T,J2T, sum(avar)/size(avar)

      end subroutine r1dfld


      subroutine r2dfld(cname,avar,idim1,idim2,j1,j2,k1,k2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer, dimension(2) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) ) then
        if (j1 < 1 .or. k1 < 1 .or. j2 > idim1 .or. k2 > idim2) &
           call xit('R2DFLD',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ivarv(it)%fld2d) .and. trim(ivar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ivarv(it)%fld2d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2) then
            avar(j1t:j2t,k1t:k2t)=ivarv(it)%fld2d(j1t:j2t,k1t:k2t)
          else if (ishape(1) == idim2 .and. ishape(2) == idim1) then
            do i1=k1t,k2t
              do i2=j1t,j2t
                avar(i2,i1)=ivarv(it)%fld2d(i1,i2)
              end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R2DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('R2DFLD',-3)
      end if
!
      print '("R2DFLD: ", a10, "   [",i2,"x",i2,"]  [",i2,"-",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME, IDIM1,IDIM2, J1T,J2T, K1T,K2T, sum(avar)/size(avar)

      end subroutine r2dfld


      subroutine r3dfld(cname,avar,idim1,idim2,idim3,j1,j2,k1,k2,l1,l2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1,idim2,idim3) :: avar !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer, dimension(3) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3) &
           call xit('R3DFLD',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(ivarv(it)%fld3d) &
              .and. trim(ivar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ivarv(it)%fld3d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3) then
            avar(j1t:j2t,k1t:k2t,l1t:l2t)= &
                ivarv(it)%fld3d(j1t:j2t,k1t:k2t,l1t:l2t)
          else if (ishape(1) == idim1 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim2) then
            do i2=k1t,k2t
            do i3=l1t,l2t
              avar(j1t:j2t,i2,i3)=ivarv(it)%fld3d(j1t:j2t,i3,i2)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim3) then
            do i1=j1t,j2t
            do i2=k1t,k2t
              avar(i1,i2,l1t:l2t)=ivarv(it)%fld3d(i2,i1,l1t:l2t)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              avar(i1,i2,i3)=ivarv(it)%fld3d(i2,i3,i1)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim2) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              avar(i1,i2,i3)=ivarv(it)%fld3d(i3,i1,i2)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i3=l1t,l2t
              avar(i1,k1t:k2t,i3)=ivarv(it)%fld3d(i3,k1t:k2t,i1)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R3DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('R3DFLD',-3)
      end if
!
      print '("R3DFLD: ", a10, "   [",i2,"x",i2,"x",i2,"]  [",i2,"-",i2,"]  [",i2,"-",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME,IDIM1,IDIM2,IDIM3,J1T,J2T,K1T,K2T,L1T,L2T, sum(avar)/size(avar)

      end subroutine r3dfld


      subroutine r4dfld(cname,avar,idim1,idim2,idim3,idim4,j1,j2,k1,k2,l1,l2,m1,m2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer :: m1t !<
integer :: m2t !<
integer, dimension(4) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) &
           .and. present(m1) .and. present(m2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 .or. m1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3 &
             .or. m2 > idim4) &
           call xit('R4DFLD',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
        m1t=m1
        m2t=m2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
        m1t=1
        m2t=idim4
      end if
!
      print '(2a10,32i5)', 'R4DFLD: ', cname,idim1,idim2,idim3,idim4,j1t,j2t,k1t,k2t,l1t,l2t,m1t,m2t

      ichck=0
      do it=1,itot
        if (allocated(ivarv(it)%fld4d) &
              .and. trim(ivar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(ivarv(it)%fld4d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3 .and. ishape(4) == idim4) then
            avar(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)= &
                ivarv(it)%fld4d(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R4DFLD',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
        call xit('R4DFLD',-3)
      end if
!
      end subroutine r4dfld


      subroutine r0dfldrs(cname,avar)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out) :: avar !<
!
      ichck=0
      do it=1,itot
        if (abs(rvarv(it)%fld0d+ynax) > ysmallx .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
          avar=rvarv(it)%fld0d
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), ' IN LIST OF RESTART VARIABLES'
        call xit('R0DFLDRS',-1)
      end if
!
      print '(2a10,es12.2)', 'R0DFLDRS: ', cname, avar

      end subroutine r0dfldrs


      subroutine r1dfldrs(cname,avar,idim1,j1,j2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1) :: avar !<
integer, intent(in) :: idim1 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer :: j1t !<
integer :: j2t !<
integer, dimension(1) :: ishape !<
!
      if (present(j1) .and. present(j2) ) then
        if (j1 < 1 .or. j2 > idim1) call xit('R1DFLDRS',-1)
        j1t=j1
        j2t=j2
      else
        j1t=1
        j2t=idim1
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld1d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld1d)
          if (ishape(1) == idim1) then
            avar(j1t:j2t)=rvarv(it)%fld1d(j1t:j2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R1DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('R1DFLDRS',-3)
      end if
!
      print '("R1DFLDRS: ", a10, "   [",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME,IDIM1,J1T,J2T, sum(avar)/size(avar)

      end subroutine r1dfldrs


      subroutine r2dfldrs(cname,avar,idim1,idim2,j1,j2,k1,k2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1,idim2) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer, dimension(2) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) ) then
        if (j1 < 1 .or. k1 < 1 .or. j2 > idim1 .or. k2 > idim2) &
           call xit('R2DFLDRS',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld2d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld2d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2) then
            avar(j1t:j2t,k1t:k2t)=rvarv(it)%fld2d(j1t:j2t,k1t:k2t)
          else if (ishape(1) == idim2 .and. ishape(2) == idim1) then
            do i1=k1t,k2t
            do i2=j1t,j2t
              avar(i2,i1)=rvarv(it)%fld2d(i1,i2)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R2DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('R2DFLDRS',-3)
      end if
!
      print '("R2DFLDRS: ", a10, "   [",i2,"x",i2,"]  [",i2,"-",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME, IDIM1,IDIM2, J1T,J2T, K1T,K2T, sum(avar)/size(avar)

      end subroutine r2dfldrs


      subroutine r3dfldrs(cname,avar,idim1,idim2,idim3,j1,j2,k1,k2,l1,l2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1,idim2,idim3) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer, dimension(3) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3) &
           call xit('R3DFLDRS',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
      end if
!
      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld3d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld3d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3) then
            avar(j1t:j2t,k1t:k2t,l1t:l2t)= &
                rvarv(it)%fld3d(j1t:j2t,k1t:k2t,l1t:l2t)
          else if (ishape(1) == idim1 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim2) then
            do i2=k1t,k2t
            do i3=l1t,l2t
              avar(j1t:j2t,i2,i3)=rvarv(it)%fld3d(j1t:j2t,i3,i2)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim3) then
            do i1=j1t,j2t
            do i2=k1t,k2t
              avar(i1,i2,l1t:l2t)=rvarv(it)%fld3d(i2,i1,l1t:l2t)
            end do
            end do
          else if (ishape(1) == idim2 .and. ishape(2) == idim3 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              avar(i1,i2,i3)=rvarv(it)%fld3d(i2,i3,i1)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim1 &
               .and. ishape(3) == idim2) then
            do i1=j1t,j2t
            do i2=k1t,k2t
            do i3=l1t,l2t
              avar(i1,i2,i3)=rvarv(it)%fld3d(i3,i1,i2)
            end do
            end do
            end do
          else if (ishape(1) == idim3 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim1) then
            do i1=j1t,j2t
            do i3=l1t,l2t
              avar(i1,k1t:k2t,i3)=rvarv(it)%fld3d(i3,k1t:k2t,i1)
            end do
            end do
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R3DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('R3DFLDRS',-3)
      end if
!
      print '("R3DFLDRS: ", a10, "   [",i2,"x",i2,"x",i2,"]  [",i2,"-",i2,"]  [",i2,"-",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME,IDIM1,IDIM2,IDIM3,J1T,J2T,K1T,K2T,L1T,L2T, sum(avar)/size(avar)

      end subroutine r3dfldrs


      subroutine r4dfldrs(cname,avar,idim1,idim2,idim3,idim4,j1,j2,k1,k2,l1,l2,m1,m2)
!
      use iodat
!
      implicit real (a-h,o-z),integer (i-n)
!
character(len=*), intent(in) :: cname !<
real, intent(out), dimension(idim1,idim2,idim3,idim4) :: avar !<
integer, intent(in) :: idim1 !<
integer, intent(in) :: idim2 !<
integer, intent(in) :: idim3 !<
integer, intent(in) :: idim4 !<
integer, optional :: j1 !<
integer, optional :: j2 !<
integer, optional :: k1 !<
integer, optional :: k2 !<
integer, optional :: l1 !<
integer, optional :: l2 !<
integer, optional :: m1 !<
integer, optional :: m2 !<
integer :: j1t !<
integer :: j2t !<
integer :: k1t !<
integer :: k2t !<
integer :: l1t !<
integer :: l2t !<
integer :: m1t !<
integer :: m2t !<
integer, dimension(4) :: ishape !<
!
      if (present(j1) .and. present(j2) &
           .and. present(k1) .and. present(k2) &
           .and. present(l1) .and. present(l2) &
           .and. present(m1) .and. present(m2) ) then
        if (j1 < 1 .or. k1 < 1 .or. l1 < 1 .or. m1 < 1 &
             .or. j2 > idim1 .or. k2 > idim2 .or. l2 > idim3 &
             .or. m2 > idim4) &
           call xit('R4DFLDRS',-1)
        j1t=j1
        j2t=j2
        k1t=k1
        k2t=k2
        l1t=l1
        l2t=l2
        m1t=m1
        m2t=m2
      else
        j1t=1
        j2t=idim1
        k1t=1
        k2t=idim2
        l1t=1
        l2t=idim3
        m1t=1
        m2t=idim4
      end if
!
      print '(2a10,32i5)', 'R4DFLDRS',cname,idim1,idim2,idim3,idim4,j1t,j2t,k1t,k2t,l1t,l2t,m1t,m2t

      ichck=0
      do it=1,itot
        if (allocated(rvarv(it)%fld4d) &
              .and. trim(rvar(it)%name) == trim(cname) ) then
          ichck=1
!
          ishape=shape(rvarv(it)%fld4d)
          if (ishape(1) == idim1 .and. ishape(2) == idim2 &
               .and. ishape(3) == idim3 .and. ishape(4) == idim4) then
            avar(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)= &
                rvarv(it)%fld4d(j1t:j2t,k1t:k2t,l1t:l2t,m1t:m2t)
          else
            print*,'INCOMPATIBLE DIMENSIONS VARIABLE ',trim(cname)
            call xit('R4DFLDRS',-2)
          end if
        end if
      end do
      if (ichck==0) then
        print*,'NO VARIABLE ',trim(cname), &
               ' IN LIST OF RESTART VARIABLES'
        call xit('R4DFLDRS',-3)
      end if
!
      end subroutine r4dfldrs


      subroutine wncdat(file_name)
!
      use iodat
      use netcdf
!
      implicit none
!
integer :: is !<
integer :: it !<
integer :: nd !<
integer :: iv !<
integer :: ichck !<
integer :: idim !<

character(len=*), intent(in) :: file_name !<
integer :: ncid !<
integer :: fil_varid !<
integer :: vartype !<
integer, dimension(ndim) :: lvl_dimid !<
integer, dimension(ndim) :: lvl_varid !<
integer, dimension(itot) :: var_varid !<
integer, dimension(1) :: dimd1d !<
integer, dimension(1) :: cnt1d !<
integer, dimension(2) :: dimd2d !<
integer, dimension(2) :: cnt2d !<
integer, dimension(3) :: dimd3d !<
integer, dimension(3) :: cnt3d !<
integer, dimension(4) :: dimd4d !<
integer, dimension(4) :: cnt4d !<

      vartype = nf90_real8
!
!     * create output file.
!
      call check (nf90_create(trim(file_name)//'.nc', nf90_hdf5, ncid) )                ! ??? was nf90_clobber
!
!     * define the dimensions.
!
      do nd=1,ndim
        if (dim(nd)%flgo == 1) then
          call check(nf90_def_dim(ncid, trim(dim(nd)%name), dim(nd)%size, lvl_dimid(nd)) )
        end if
      end do
!
!     * define the coordindate variables.
!
      do nd=1,ndim
        if (dim(nd)%flgo == 1) then
          call check(nf90_def_var(ncid, trim(dim(nd)%name), &
                                   vartype, lvl_dimid(nd), &
                                   lvl_varid(nd)) )
        end if
      end do
!
!     * assign attributes to coordinate variables.
!
      do nd=1,ndim
        if (dim(nd)%flgo == 1) then
          call check(nf90_put_att(ncid, lvl_varid(nd), "units",     trim(dim(nd)%units)) )
          call check(nf90_put_att(ncid, lvl_varid(nd), "long_name", trim(dim(nd)%lname)) )
        end if
      end do
!
!      define the netcdf variables for each field.
!
      iv=0
      do it=1,itot
        ichck=0
        if (abs(ovarv(it)%fld0d+ynax) > ysmallx) then
          ichck=1
          iv=iv+1
          call check(nf90_def_var(ncid,trim(ovar(it)%name), &
                                   vartype, var_varid(iv)) )
        else if (allocated(ovarv(it)%fld1d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=ovar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd1d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(ovar(it)%name), &
                                   vartype, dimd1d, var_varid(iv)) )
        else if (allocated(ovarv(it)%fld2d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=ovar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd2d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(ovar(it)%name), &
                                   vartype, dimd2d, var_varid(iv)) )
        else if (allocated(ovarv(it)%fld3d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=ovar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd3d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(ovar(it)%name), &
                                   vartype, dimd3d, var_varid(iv)) )
        else if (allocated(ovarv(it)%fld4d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=ovar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd4d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(ovar(it)%name), &
                                   vartype, dimd4d, var_varid(iv)) )
        end if
!
!       * assign attributes to the variable.
!
        if (ichck == 1) then
          call check(nf90_put_att(ncid, var_varid(iv), "units"     , trim(ovar(it)%units) ) )
          call check(nf90_put_att(ncid, var_varid(iv), "long_name" , trim(ovar(it)%lname) ) )
!           call check( nf90_put_att(ncid, var_varid(iv), "_FillValue", ynax) )
          call check(nf90_def_var_deflate(ncid, var_varid(iv), 1, 1, 2) )                              ! ??? add compression level 2
        end if
      end do
!
!     * end define mode.
!
      call check(nf90_enddef(ncid) )
!
!     * write the level data.
!
      do nd=1,ndim
        if (dim(nd)%flgo == 1) then
          call check(nf90_put_var(ncid, lvl_varid(nd), dim(nd)%val) )
        end if
      end do
!
!     * write data for each field.
!
      iv=0
      do it=1,itot
        if (abs(ovarv(it)%fld0d+ynax) > ysmallx) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      ovarv(it)%fld0d) )
        else if (allocated(ovarv(it)%fld1d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      ovarv(it)%fld1d) )
        else if (allocated(ovarv(it)%fld2d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      ovarv(it)%fld2d) )
        else if (allocated(ovarv(it)%fld3d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      ovarv(it)%fld3d) )
        else if (allocated(ovarv(it)%fld4d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      ovarv(it)%fld4d) )
        end if
      end do
!
!     * close the file.
!
      call check(nf90_close(ncid) )
!
      contains
      subroutine check(status)
integer, intent (in) :: status !<

      if (status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      end subroutine check
      end subroutine wncdat


      subroutine rdncdatrs(file_name)
!
      use iodat
      use netcdf
!
      implicit none
!
integer :: nd !<
integer :: it !<
integer :: iv !<
character(len=*), intent(in) :: file_name !<
integer :: ncid !<
integer :: fil_varid !<
integer, dimension(ndim) :: lvl_dimid !<
integer, dimension(ndim) :: lvl_varid !<
integer, dimension(itot) :: var_varid !<
character(len=64) :: str_units !<
character(len=64) :: str_long !<

      print *,'RDNCDATRS. Open file:', file_name
!
      call check(nf90_open(trim(file_name)//'.nc', nf90_nowrite, ncid) )
!
!     * allocate memory.
!
      allocate(dimt(ndim))
!
!     * read the dimensions.
!
      do nd=1,ndim
        if (dim(nd)%flgrs == 1) then
          call check(nf90_inq_dimid(ncid, trim(dim(nd)%name), lvl_dimid(nd)) )
          call check(nf90_inquire_dimension(ncid, lvl_dimid(nd), len=dimt(nd)%size) )
          if (dimt(nd)%size /= dim(nd)%size) then
            print*,'CONFLICTING FIELD DIMENSION ',trim(dim(nd)%name)
            call xit('RDNCDATRS',-1)
          end if
        end if
      end do
!
!      find and read fields.
!
      iv=0
      do it=1,itot
        if (abs(rvarv(it)%fld0d+ynax) > ysmallx) then
          iv=iv+1
          call check(nf90_inq_varid(ncid, trim(rvar(it)%name), var_varid(iv)) )
          call check(nf90_get_var  (ncid, var_varid(iv), rvarv(it)%fld0d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDATRS. Read 0D var: ', RVAR(IT)%NAME, str_long, str_units, RVARV(IT)%FLD0D
        else if (allocated(rvarv(it)%fld1d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid,trim(rvar(it)%name), var_varid(iv)) )
          call check(nf90_get_var  (ncid, var_varid(iv), rvarv(it)%fld1d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDATRS. Read 1D var: ', RVAR(IT)%NAME, str_long, str_units, sum(RVARV(IT)%FLD1D)/size(RVARV(IT)%FLD1D)
        else if (allocated(rvarv(it)%fld2d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid,trim(rvar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), rvarv(it)%fld2d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDATRS. Read 2D var: ', RVAR(IT)%NAME, str_long, str_units, sum(RVARV(IT)%FLD2D)/size(RVARV(IT)%FLD2D)
        else if (allocated(rvarv(it)%fld3d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid,trim(rvar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), rvarv(it)%fld3d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDATRS. Read 3D var: ', RVAR(IT)%NAME, str_long, str_units, sum(RVARV(IT)%FLD3D)/size(RVARV(IT)%FLD3D)
        else if (allocated(rvarv(it)%fld4d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid,trim(rvar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), rvarv(it)%fld4d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDATRS. Read 4D var: ', RVAR(IT)%NAME, str_long, str_units, sum(RVARV(IT)%FLD4D)/size(RVARV(IT)%FLD4D)
        end if
      end do
!
!     * deallocation.
!
      deallocate(dimt)
!
      contains
      subroutine check(status)
integer, intent (in) :: status !<

      if (status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      end subroutine check
      end subroutine rdncdatrs


      subroutine rdncdat(file_name)
!
      use iodat
      use netcdf
!
      implicit none
!
integer :: nd !<
integer :: it !<
integer :: iv !<
character(len=*), intent(in) :: file_name !<
integer :: ncid !<
integer :: fil_varid !<
integer, dimension(ndim) :: lvl_dimid !<
integer, dimension(ndim) :: lvl_varid !<
integer, dimension(itot) :: var_varid !<
character(len=64) :: str_units !<
character(len=64) :: str_long !<

      print *,'RDNCDAT. Open file:', file_name
!
      call check(nf90_open(trim(file_name)//'.nc', nf90_nowrite, ncid) )
!
!     * allocate memory.
!
      allocate(dimt(ndim))
!
!     * read the dimensions.
!
      do nd=1,ndim
        if (dim(nd)%flgi == 1) then
          call check(nf90_inq_dimid(ncid, trim(dim(nd)%name), lvl_dimid(nd)) )
          call check(nf90_inquire_dimension(ncid, lvl_dimid(nd), len=dimt(nd)%size) )
          if (dimt(nd)%size /= dim(nd)%size) then
            print *,'CONFLICTING FIELD DIMENSION ',trim(dim(nd)%name)
            call xit('RDNCDATRS',-2)
          end if
        end if
      end do
!
!      find and read fields.
!
      iv=0
      do it=1,itot
        if (abs(ivarv(it)%fld0d+ynax) > ysmallx) then
          iv=iv+1
          call check(nf90_inq_varid(ncid, trim(ivar(it)%name), var_varid(iv)) )
          call check(nf90_get_var  (ncid, var_varid(iv), ivarv(it)%fld0d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDAT. Read 0D var: ', IVAR(IT)%NAME, str_long, str_units, IVARV(IT)%FLD0D
        else if (allocated(ivarv(it)%fld1d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid, trim(ivar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), ivarv(it)%fld1d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDAT. Read 1D var: ', IVAR(IT)%NAME, str_long, str_units, sum(IVARV(IT)%FLD1D)/size(IVARV(IT)%FLD1D)
        else if (allocated(ivarv(it)%fld2d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid, trim(ivar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), ivarv(it)%fld2d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDAT. Read 2D var: ', IVAR(IT)%NAME, str_long, str_units, sum(IVARV(IT)%FLD2D)/size(IVARV(IT)%FLD2D)
        else if (allocated(ivarv(it)%fld3d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid, trim(ivar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), ivarv(it)%fld3d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDAT. Read 3D var: ', IVAR(IT)%NAME, str_long, str_units, sum(IVARV(IT)%FLD3D)/size(IVARV(IT)%FLD3D)
        else if (allocated(ivarv(it)%fld4d) ) then
          iv=iv+1
          call check(nf90_inq_varid(ncid, trim(ivar(it)%name), var_varid(iv)) )
          call check(nf90_get_var(ncid, var_varid(iv), ivarv(it)%fld4d) )
          call check(nf90_get_att  (ncid, var_varid(iv), "units"    , str_units) )
          call check(nf90_get_att  (ncid, var_varid(iv), "long_name", str_long) )
          print '(i4," ",a,a8,a60,a12,es16.2)', it, 'RDNCDAT. Read 4D var: ', IVAR(IT)%NAME, str_long, str_units, sum(IVARV(IT)%FLD4D)/size(IVARV(IT)%FLD4D)
        end if
      end do
!
!     * deallocation.
!
      deallocate(dimt)
!
      contains
      subroutine check(status)
integer, intent (in) :: status !<

      if (status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      end subroutine check
      end subroutine rdncdat


      subroutine wncdatrs(file_name)
!
      use iodat
      use netcdf
!
      implicit none
!
integer :: is !<
integer :: it !<
integer :: nd !<
integer :: iv !<
integer :: ichck !<
integer :: idim !<

character(len=*), intent(in) :: file_name !<
integer :: ncid !<
integer :: fil_varid !<
integer :: vartype !<
integer, dimension(ndim) :: lvl_dimid !<
integer, dimension(ndim) :: lvl_varid !<
integer, dimension(itot) :: var_varid !<
integer, dimension(1) :: dimd1d !<
integer, dimension(1) :: cnt1d !<
integer, dimension(2) :: dimd2d !<
integer, dimension(2) :: cnt2d !<
integer, dimension(3) :: dimd3d !<
integer, dimension(3) :: cnt3d !<
integer, dimension(4) :: dimd4d !<
integer, dimension(4) :: cnt4d !<

      vartype = nf90_real8
!
!     * create output file.
!
      call check (nf90_create(trim(file_name)//'.nc', nf90_hdf5, ncid) )                        ! ??? was nf90_clobber

!
!     * define the dimensions.
!
      do nd=1,ndim
        if (dim(nd)%flgrs == 1) then
          call check(nf90_def_dim(ncid, trim(dim(nd)%name), dim(nd)%size, lvl_dimid(nd)) )
        end if
      end do
!
!     * define the coordindate variables.
!
      do nd=1,ndim
        if (dim(nd)%flgrs == 1) then
          call check(nf90_def_var(ncid, trim(dim(nd)%name), &
                                   vartype, lvl_dimid(nd), &
                                   lvl_varid(nd)) )
        end if
      end do
!
!     * assign attributes to coordinate variables.
!
      do nd=1,ndim
        if (dim(nd)%flgrs == 1) then
          call check(nf90_put_att(ncid, lvl_varid(nd), "units", &
                                   trim(dim(nd)%units)) )
          call check(nf90_put_att(ncid, lvl_varid(nd), "long_name", &
                                    trim(dim(nd)%lname)) )
        end if
      end do
!
!      define the netcdf variables for each field.
!
      iv=0
      do it=1,itot
        ichck=0
        if (abs(rvarv(it)%fld0d+ynax) > ysmallx) then
          ichck=1
          iv=iv+1
          call check(nf90_def_var(ncid,trim(rvar(it)%name), vartype, var_varid(iv)) )
        else if (allocated(rvarv(it)%fld1d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=rvar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd1d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(rvar(it)%name), vartype, dimd1d, var_varid(iv)) )
        else if (allocated(rvarv(it)%fld2d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=rvar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd2d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(rvar(it)%name), vartype, dimd2d, var_varid(iv)) )
        else if (allocated(rvarv(it)%fld3d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=rvar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd3d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(rvar(it)%name), vartype, dimd3d, var_varid(iv)) )
        else if (allocated(rvarv(it)%fld4d) ) then
          ichck=1
          iv=iv+1
          idim=0
          do is=1,ismx
            ctmp=rvar(it)%dim(is)
            if (ctmp /= cna) then
              idim=idim+1
              do nd=1,ndim
                if (trim(ctmp) == trim(dim(nd)%name) ) then
                  dimd4d(idim)=lvl_varid(nd)
                end if
              end do
            end if
          end do
          call check(nf90_def_var(ncid,trim(rvar(it)%name), vartype, dimd4d, var_varid(iv)) )
        end if
!
!       * assign attributes to the variable.
!
        if (ichck == 1) then
          call check(nf90_put_att(ncid, var_varid(iv), "units"     , trim(rvar(it)%units) ) )
          call check(nf90_put_att(ncid, var_varid(iv), "long_name" , trim(rvar(it)%lname) ) )
!           call check( nf90_put_att(ncid, var_varid(iv), "_FillValue", ynax) )
          call check(nf90_def_var_deflate(ncid, var_varid(iv), 1, 1, 9) )                              ! ??? add compression
        end if
      end do
!
!     * end define mode.
!
      call check(nf90_enddef(ncid) )
!
!     * write the level data.
!
      do nd=1,ndim
        if (dim(nd)%flgrs == 1) then
          call check(nf90_put_var(ncid, lvl_varid(nd), dim(nd)%val) )
        end if
      end do
!
!     * write data for each field.
!
      iv=0
      do it=1,itot
        if (abs(rvarv(it)%fld0d+ynax) > ysmallx) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      rvarv(it)%fld0d) )
        else if (allocated(rvarv(it)%fld1d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      rvarv(it)%fld1d) )
        else if (allocated(rvarv(it)%fld2d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      rvarv(it)%fld2d) )
        else if (allocated(rvarv(it)%fld3d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      rvarv(it)%fld3d) )
        else if (allocated(rvarv(it)%fld4d) ) then
          iv=iv+1
          call check(nf90_put_var(ncid, var_varid(iv), &
                      rvarv(it)%fld4d) )
        end if
      end do
!
!     * close the file.
!
      call check(nf90_close(ncid) )
!
      contains
      subroutine check(status)
integer, intent (in) :: status !<

      if (status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      end subroutine check
      end subroutine wncdatrs
#endif
