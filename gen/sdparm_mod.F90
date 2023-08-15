!> \file
!> \brief Basic constants and arrays for PLA method.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
module sdparm
  !
  use mbnds, only : bnds
  use fpdef, only : r8, r4
  !
  implicit none
  save
  !
  !     * numerical and mathematical constants.
  !
  integer, parameter :: ifyes=1 !<
  integer, parameter :: ifno =0 !<
  real, parameter :: ysmall  =9.e-30 !<
  real, parameter :: ysec    =0.99 !<
  real, parameter :: ysecs   =0.001 !<
  character(len=1), parameter :: cna=' ' !<
  !
  !     * physical and chemical constants.
  !
  real, parameter :: ace     =1. ! accommodation coefficient
  real, parameter :: akb     =1.380662e-23 ! boltzmann constant (j/k)
  real, parameter :: ara     =1. ! relative acidity
  real, parameter :: atune   =1. ! tuning factor for nucleation
  real, parameter :: avo     =6.022045e+23 ! avogadro constant (1/mol)
  !
  !     * molecular weights.
  !
  real, parameter :: wh2so4  =98.073e-03 ! molecular weight of sulphuric
  ! acid (kg/mol)
  real, parameter :: wso4    =96.058e-03 ! molecular weight of sulphate
  real, parameter :: wnh3    =17.030e-03 ! molecular weight of nh3 (kg/mol)
  real, parameter :: ws      =32.060e-03 ! molecular weight of s (kg/mol)
  real, parameter :: wamsul  =wh2so4+2.*wnh3 !<
  !                                              ! molecular weight of (nh4)2so4
  !
  !     * densities.
  !
  real, parameter :: dnh2o   =1.e+03 !<
  !
  !     * key array size parameters and other numerical parameters.
  !
  real,     parameter :: ylarge=1.e-01_r8*huge(ysec) !<
  real,     parameter :: ylarges=0.99_r8*ylarge !<
  real,     parameter :: ytiny=10._r8*tiny(ysec) !<
  real,     parameter :: yna=-99999._r8 !<
  real,     parameter :: r0=1.e-06_r8 !<
  real,     parameter :: r0p=r0**3 !<
  real,     parameter :: ypi=3.141592653589793_r8 !<
  real,     parameter :: sqrtpi=1.772453850905516_r8 !<
  real,     parameter :: ycnst=4._r8*ypi/3._r8 !<
  real(r8), parameter :: tstt2=1. !<
  real(r4), parameter :: tstt1=1. !<
  real,     parameter :: tstt=1. !<
  real(r8), parameter :: ylarge8=1.e-09_r8*huge(tstt2) !<
  real(r8), parameter :: ytiny8=10._r8*tiny(tstt2) !<
  logical,  parameter :: kpext=.true. !<
  logical,  parameter :: kpint=.false. !<
  integer,  parameter :: ilarge=huge(1) !<
  integer,  parameter :: ina=nint(yna) !<
  real    :: drydn0 !<
  integer :: isatr !<
  integer :: idrbm !<
  integer :: kext     = 0  !<
  integer :: kint     = 0  !<
  integer :: isaert   = 0  !<
  integer :: isaext   = 0  !<
  integer :: isaextb  = 0  !<
  integer :: isaint   = 0  !<
  integer :: isaintb  = 0  !<
  integer :: iswett   = 0  !<
  integer :: iswext   = 0  !<
  integer :: iswint   = 0  !<
  integer :: kwext    = 0  !<
  integer :: kwint    = 0  !<
  integer :: ntracs   = 0  !<
  integer :: kextso4  = 0  !<
  integer :: kintso4  = 0  !<
  integer :: isextso4 = 0  !<
  integer :: isintso4 = 0  !<
  integer :: isextss  = 0  !<
  integer :: isintss  = 0  !<
  integer :: isextno3 = 0  !<
  integer :: isintno3 = 0  !<
  integer :: isextcl  = 0  !<
  integer :: isintcl  = 0  !<
  integer :: isextoc  = 0  !<
  integer :: isintoc  = 0  !<
  integer :: isextbc  = 0  !<
  integer :: isintbc  = 0  !<
  integer :: isextmd  = 0  !<
  integer :: isintmd  = 0  !<
  integer :: kextsac  = 0  !<
  integer :: kintsac  = 0  !<
  integer :: isextsac = 0  !<
  integer :: isintsac = 0  !<
  integer :: iso4s    = 0  !<
  integer :: isss     = 0  !<
  integer :: ino3s    = 0 !<
  integer :: icls     = 0  !<
  integer :: iocs     = 0  !<
  integer :: ibcs     = 0  !<
  integer :: imds     = 0  !<
  integer :: isacs    = 0  !<
  integer :: kextss   = 0  !<
  integer :: kextno3  = 0  !<
  integer :: kextcl   = 0  !<
  integer :: kextoc   = 0  !<
  integer :: kextbc   = 0  !<
  integer :: kextmd   = 0  !<
  integer :: kintss   = 0  !<
  integer :: kintno3  = 0  !<
  integer :: kintcl   = 0  !<
  integer :: kintoc   = 0  !<
  integer :: kintbc   = 0  !<
  integer :: kintmd   = 0  !<
  integer :: iexkap   = 0  !<
  integer :: iinkap   = 0  !<
  integer :: insex    = 0  !<
  integer :: infex    = 0  !<
  integer :: imsex    = 0  !<
  integer :: imfex    = 0  !<
  integer :: insin    = 0  !<
  integer :: infin    = 0  !<
  integer :: jgs6     = 0  !<
  integer :: jgsp     = 0  !<
  integer :: jso2     = 0  !<
  integer :: jhpo     = 0  !<
  integer :: ngas     = 0  !<
  integer :: ntract   = 0  !<
  !
  !     * derived-type pla parameter arrays.
  !
  real, allocatable, dimension(:) :: pedphis !<
  real, allocatable, dimension(:) :: pephiss !<
  real, allocatable, dimension(:) :: pedryrb !<
  real, allocatable, dimension(:) :: pedryrc !<
  real, allocatable, dimension(:) :: pidphis !<
  real, allocatable, dimension(:) :: piphiss !<
  real, allocatable, dimension(:) :: pidryrb !<
  real, allocatable, dimension(:) :: pidryrc !<
  type(bnds), allocatable, dimension(:) :: pedryr,pidryr
  integer, allocatable, dimension(:) :: peismin !<
  integer, allocatable, dimension(:) :: peismax !<
  integer, allocatable, dimension(:) :: peismnk !<
  integer, allocatable, dimension(:) :: peismxk !<
  integer, allocatable, dimension(:) :: piismin !<
  integer, allocatable, dimension(:) :: piismax !<
  type ptrant
    integer :: idrb !<
    logical, pointer, dimension(:) :: flg !<
    type(bnds), pointer, dimension(:) :: psib,phib,dphib
  end type ptrant
  type(ptrant), pointer, dimension(:) :: pext,pint
  !
  !     * arrays that link tracer arrays to basic aerosol properties arrays.
  !
  type stextt
    integer :: ityp !<
    integer :: isi !<
    integer :: ism !<
    integer :: isn !<
  end type stextt
  type stext
    type(stextt), allocatable, dimension(:) :: isaer,iswet
  end type stext
  type(stext) :: sextf
  type stintt
    integer :: isi !<
    integer :: itypt !<
    integer :: isn !<
    integer, allocatable, dimension(:) :: ityp !<
    integer, allocatable, dimension(:) :: ism !<
  end type stintt
  type stint
    type(stintt), allocatable, dimension(:) :: isaer,iswet
  end type stint
  type(stint) :: sintf
  !
  !     * basic aerosol properties arrays for externally mixed aerosol types.
  !
  type textt
    integer :: isec !<
    integer :: idrb !<
    integer :: ntbl !<
    integer, allocatable, dimension(:) :: iso !<
    real :: radb !<
    real :: rade !<
    real :: dens !<
    real :: molw !<
    real :: nuio !<
    real :: dpst !<
    real :: dpstar !<
    real :: kappa !<
    real :: stick !<
    character(len=70) :: name !<
    real, allocatable, dimension(:) :: psim !<
    real, allocatable, dimension(:) :: dryrc !<
    logical, allocatable, dimension(:,:) :: flg !<
    type(bnds), allocatable, dimension(:) :: phi,dryr
    type(bnds), allocatable, dimension(:,:) :: psib,phib,dphib
  end type textt
  type text
    type(textt), allocatable, dimension(:) :: tp
  end type text
  type(text) :: aextf
  !
  !     * basic aerosol properties arrays for internally mixed aerosol types.
  !
  type tintt
    integer :: iscb !<
    integer :: isce !<
    real :: dens !<
    real :: molw !<
    real :: nuio !<
    real :: kappa !<
    character(len=70) :: name !<
  end type tintt
  type tintm
    integer :: isec !<
    integer :: idrb !<
    integer :: ntbl !<
    integer, allocatable, dimension(:) :: iso !<
    real :: radb !<
    real :: rade !<
    real :: dpst !<
    real :: dpstar !<
    real :: stick !<
    real, allocatable, dimension(:) :: psim !<
    real, allocatable, dimension(:) :: dryrc !<
    logical, allocatable, dimension(:,:) :: flg !<
    type(bnds), allocatable, dimension(:) :: phi,dryr
    type(bnds), allocatable, dimension(:,:) :: psib,phib,dphib
    type(tintt), allocatable, dimension(:) :: tp
  end type tintm
  type(tintm) :: aintf
  !
  integer, allocatable, dimension(:) :: iinso4 !<
  integer, allocatable, dimension(:) :: iexso4 !<
  integer, allocatable, dimension(:) :: itso4 !<
  integer, allocatable, dimension(:) :: iinss !<
  integer, allocatable, dimension(:) :: iexss !<
  integer, allocatable, dimension(:) :: itss !<
  integer, allocatable, dimension(:) :: iinno3 !<
  integer, allocatable, dimension(:) :: iexno3 !<
  integer, allocatable, dimension(:) :: itno3 !<
  integer, allocatable, dimension(:) :: iincl !<
  integer, allocatable, dimension(:) :: iexcl !<
  integer, allocatable, dimension(:) :: itcl !<
  integer, allocatable, dimension(:) :: iinoc !<
  integer, allocatable, dimension(:) :: iexoc !<
  integer, allocatable, dimension(:) :: itoc !<
  integer, allocatable, dimension(:) :: iinbc !<
  integer, allocatable, dimension(:) :: iexbc !<
  integer, allocatable, dimension(:) :: itbc !<
  integer, allocatable, dimension(:) :: iinmd !<
  integer, allocatable, dimension(:) :: iexmd !<
  integer, allocatable, dimension(:) :: itmd !<
  integer, allocatable, dimension(:) :: iinsac !<
  integer, allocatable, dimension(:) :: iexsac !<
  integer, allocatable, dimension(:) :: itsac !<
  !
  !     * parameters for coagulation calculations.
  !
  logical :: kcoag !<
  data kcoag / .true. /
  type tcoag
    integer :: isec !<
    real :: dpstar !<
  end type tcoag
  type(tcoag) :: coagp
  integer, allocatable, dimension(:)   :: iro0 !<
  integer, allocatable, dimension(:,:) :: iro !<
  integer, allocatable, dimension(:,:) :: itr !<
  integer, allocatable, dimension(:,:) :: itrm !<
  !
  integer :: isfint !<
  integer :: isfintb !<
  integer :: isfintm !<
  integer :: isftri !<
  integer :: isftrim !<
  data isfint  / 0 /
  data isfintb / 0 /
  data isfintm / 0 /
  data isftri  / 0 /
  data isftrim / 0 /
  !
  real, allocatable, dimension(:) :: fidryrc !<
  real, allocatable, dimension(:) :: fidryrb !<
  real(r8), allocatable, dimension(:) :: fidryvb !<
  real, allocatable, dimension(:,:) :: fiphib0 !<
  type(bnds), allocatable, dimension(:) :: fiphi,fidryr
  !
  !     * aerosol properties arrays for ex- and internally mixed
  !     * aerosol types for hygroscopic growth calculations.
  !
  type tatg
    integer :: ntstp !<
    real, allocatable, dimension(:) :: radt !<
  end type tatg
  type tamg
    type(tatg), allocatable, dimension(:) :: sec
  end type tamg
  type(tamg) :: aextfg,aintfg
  !
end module sdparm
