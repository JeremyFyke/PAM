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
  integer,  parameter :: ifyes=1 !<
  integer,  parameter :: ifno =0 !<
  real,     parameter :: ysmall  =9.e-30 !<
  real,     parameter :: ysec    =0.99 !<
  real,     parameter :: ysecs   =0.001 !<
  real,     parameter :: ylarge=1.e-01_r8*huge(ysec) !<
  real,     parameter :: ylarges=0.99_r8*ylarge !<
  real,     parameter :: ytiny=10._r8*tiny(ysec) !<
  real,     parameter :: yna=-99999._r8 !<
  real,     parameter :: r0=1.e-06_r8 !<
  real,     parameter :: r0p=r0**3 !<
  real,     parameter :: ypi=3.141592653589793_r8 !<
  real,     parameter :: sqrtpi=1.772453850905516_r8 !<
  real,     parameter :: ycnst=4._r8*ypi/3._r8 !<
  real(r8), parameter :: tstt2=1._r8 !<
  real(r4), parameter :: tstt1=1. !<
  real,     parameter :: tstt=1. !<
  real(r8), parameter :: ylarge8=1.e-09_r8*huge(tstt2) !<
  real(r8), parameter :: ytiny8=10._r8*tiny(tstt2) !<
  logical,  parameter :: kpext=.true. !<
  logical,  parameter :: kpint=.false. !<
  integer,  parameter :: ilarge=huge(1) !<
  integer,  parameter :: ina=nint(yna) !<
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
  !-----------------------------------------------------------------------
  !     * properties of salts and other aerosol compounds,
  !
  real, parameter :: dnh2o   =1.e+03 !<
  !
  !     * properties saved in the following order:
  !     * 1 - (NH4)2SO4 (ammonium sulfate)
  !     * 2 - (NH4)3H(SO4)2 (triammonium hydrogen disulfate)
  !     * 3 - (NH4)HSO4 (ammonium bisulfate)
  !     * 4 - H(HSO4) (sulfuric acid)
  !     * 5 - NH4NO3 (ammonium nitrate)
  !     * 6 - BC (black carbon)
  !     * 7 - POM (particulate organic matter)
  !     * 8 - NaCl (sea salt)
  !     * 9 - CaCO3 (mineral dust)
  !
  integer, parameter :: nsltcmpd = 9
  integer, dimension(nsltcmpd) :: pislti = 0
  integer, dimension(nsltcmpd) :: peslti = 0
  integer, dimension(nsltcmpd) :: pispc = 0
  character(len=13), dimension(nsltcmpd), parameter:: sltname = (/&
           'nh4_2_so4    ', & ! ammonium sulphate
           'nh4_3_h_so4_2', & ! triammonium hydrogen disulfate
           'nh4_hso4     ', & ! ammonium bisulfate
           'h2so4        ', & ! sulfuric acid
           'nh4no3       ', & ! ammonium nitrate
           'black_carbon ', & ! black carbon
           'org_matter   ', & ! particulate organic matter
           'sea_salt     ', & ! sea salt
           'min_dust     ' /) ! mineral dust     
  !
  !     * densities of dry compounds
  !
  real, dimension(nsltcmpd), parameter :: densslt = (/&
           1.77E+03, & ! ammonium sulphate (kg/m3)
           1.78E+03, & ! triammonium hydrogen disulfate (kg/m3)
           1.78E+03, & ! ammonium bisulfate (kg/m3)
           1.84E+03, & ! sulfuric acid (kg/m3)
           1.72E+03, & ! ammonium nitrate (kg/m3)
           1.70E+03, & ! black carbon (kg/m3)
           1.40E+03, & ! particulate organic matter (kg/m3)
           2.17E+03, & ! sea salt (kg/m3)
           2.65E+03 /) ! mineral dust (kg/m3)
  !
  !     * number of ions from dissociation
  !
           integer, dimension(nsltcmpd), parameter :: sltnuio = (/&
           3, & ! ammonium sulphate
           5, & ! triammonium hydrogen disulfate
           2, & ! ammonium bisulfate
           1, & ! sulfuric acid
           2, & ! ammonium nitrate
           1, & ! black carbon
           1, & ! particulate organic matter
           2, & ! sea salt
           2 /) ! mineral dust
  !
  !     * number of key species molecules in chemical compound formula
  !
  integer, dimension(nsltcmpd), parameter :: pinmol = (/&
           1, & ! ammonium sulphate
           2, & ! triammonium hydrogen disulfate
           1, & ! ammonium bisulfate
           1, & ! sulfuric acid
           1, & ! ammonium nitrate
           1, & ! black carbon
           1, & ! particulate organic matter
           1, & ! sea salt
           1 /) ! mineral dust
  !
  !     * molar ranges for compounds (used in saltcmp.F90)
  !
  real, dimension(nsltcmpd), parameter :: rngsltmax = (/&
           2. , & ! ammonium sulphate
           1.5, & ! triammonium hydrogen disulfate
           1. , & ! ammonium bisulfate
           0. , & ! sulfuric acid
           0. , & ! ammonium nitrate
           0. , & ! black carbon
           0. , & ! particulate organic matter
           0. , & ! sea salt
           0.  /) ! mineral dust
  real, dimension(nsltcmpd), parameter :: rngsltstart = (/ &
           1.5, & ! ammonium sulphate
           1. , & ! triammonium hydrogen disulfate
           0. , & ! ammonium bisulfate
           -ylarge , & ! sulfuric acid
           -ylarge , & ! ammonium nitrate
           -ylarge , & ! black carbon
           -ylarge , & ! particulate organic matter
           -ylarge , & ! sea salt
           -ylarge /) ! mineral dust
  real, dimension(nsltcmpd), parameter :: rngsltend = (/ &
           ylarge , & ! ammonium sulphate
           2. , & ! triammonium hydrogen disulfate
           1.5, & ! ammonium bisulfate
           1. , & ! sulfuric acid
           ylarge , & ! ammonium nitrate
           ylarge , & ! black carbon
           ylarge , & ! particulate organic matter
           ylarge , & ! sea salt
           ylarge  /) ! mineral dust
  !
  !     * hygroscopicity
  !
  integer, parameter :: npnt=20 ! number of reference points
  real, dimension(npnt), parameter :: rhpnt = (/&
                0.100, 0.382, 0.541, 0.643, 0.714, &
                0.766, 0.807, 0.838, 0.864, 0.885, &
                0.903, 0.919, 0.932, 0.943, 0.953, &
                0.962, 0.970, 0.978, 0.984, 0.990 /)
  real, dimension(npnt,nsltcmpd) :: pkatpi !<
  data pkatpi / &
                1.4974408, 0.9838770, 0.8290761, 0.7245096, &! (nh4)2so4
                0.6532416, 0.6018254, 0.5618502, 0.5322418, &! (nh4)2so4
                0.5083230, 0.4901409, 0.4760467, 0.4655360, &! (nh4)2so4
                0.4593138, 0.4566030, 0.4571863, 0.4613250, &! (nh4)2so4
                0.4691201, 0.4825648, 0.4982601, 0.5223324, &! (nh4)2so4
                0.0000001, 0.7849647, 0.6955776, 0.6437964, &! (nh4)3h(so4)2
                0.6053923, 0.5740538, 0.5470541, 0.5256374, &! (nh4)3h(so4)2
                0.5076981, 0.4939383, 0.4834689, 0.4760607, &! (nh4)3h(so4)2
                0.4721487, 0.4710096, 0.4723652, 0.4762695, &! (nh4)3h(so4)2
                0.4827024, 0.4932989, 0.5057194, 0.5256632, &! (nh4)3h(so4)2
                1.0076270, 0.7517990, 0.7688669, 0.7300540, &! (nh4)hso4
                0.6946946, 0.6628082, 0.6333667, 0.6086277, &! (nh4)hso4
                0.5865952, 0.5685041, 0.5534195, 0.5410263, &! (nh4)hso4
                0.5322937, 0.5263818, 0.5227472, 0.5214655, &! (nh4)hso4
                0.5225968, 0.5270396, 0.5340925, 0.5477901, &! (nh4)hso4
                6.2151999, 2.4391816, 1.7912617, 1.4808251, &! h2so4
                1.2884889, 1.1546655, 1.0514783, 0.9740624, &! h2so4
                0.9092117, 0.8567778, 0.8117985, 0.7718493, &! h2so4
                0.7395788, 0.7125072, 0.6882302, 0.6668478, &! h2so4
                0.6484994, 0.6313590, 0.6202098, 0.6129278, &! h2so4
                1.3266588, 0.5646486, 0.5823150, 0.5709559, &! nh4no3
                0.5603971, 0.5560658, 0.5577084, 0.5635365, &! nh4no3
                0.5726734, 0.5830175, 0.5939313, 0.6050492, &! nh4no3
                0.6149372, 0.6238601, 0.6324733, 0.6408188, &! nh4no3
                0.6490519, 0.6587952, 0.6681154, 0.6812770, &! nh4no3
                0.       , 0.       , 0.       , 0.       , &! black carbon
                0.       , 0.       , 0.       , 0.       , &! black carbon
                0.       , 0.       , 0.       , 0.       , &! black carbon
                0.       , 0.       , 0.       , 0.       , &! black carbon
                0.       , 0.       , 0.       , 0.       , &! black carbon
                0.2      , 0.2      , 0.2      , 0.2      , &! particulate organic matter
                0.2      , 0.2      , 0.2      , 0.2      , &! particulate organic matter
                0.2      , 0.2      , 0.2      , 0.2      , &! particulate organic matter
                0.2      , 0.2      , 0.2      , 0.2      , &! particulate organic matter
                0.2      , 0.2      , 0.2      , 0.2      , &! particulate organic matter
               11.0825653, 3.9426887, 2.8485217, 2.3564157, &! sea salt
                2.0665963, 1.8737581, 1.7310804, 1.6282451, &! sea salt
                1.5455265, 1.4813753, 1.4286581, 1.3839465, &! sea salt
                1.3494499, 1.3218253, 1.2982354, 1.2785497, &! sea salt
                1.2626650, 1.2490141, 1.2412405, 1.2378957, &! sea salt
                0.05     , 0.05     , 0.05     , 0.05     , &! mineral dust
                0.05     , 0.05     , 0.05     , 0.05     , &! mineral dust
                0.05     , 0.05     , 0.05     , 0.05     , &! mineral dust
                0.05     , 0.05     , 0.05     , 0.05     , &! mineral dust
                0.05     , 0.05     , 0.05     , 0.05     /  ! mineral dust
  !                  , 0.       , 0.       , 0.       , 0.        & ! nh4cl
  !                  , 0.       , 0.       , 1.1404024, 1.0998064 & ! nh4cl
  !                  , 1.0654703, 1.0378653, 1.0145106, 0.9942313 & ! nh4cl
  !                  , 0.9783312, 0.9655310, 0.9546949, 0.9459390 & ! nh4cl
  !                  , 0.9393936, 0.9347875, 0.9335700, 0.9362975 / ! nh4cl
  !
  !     * molecular weight
  !
  real, dimension(nsltcmpd), parameter :: wslt = (/&
           132.1406E-03, & ! 1 - ammonium sulphate (kg/mol)
           247.2506E-03, & ! 2 - triammonium hydrogen disulfate (kg/mol)
           115.1104E-03, & ! 3 - ammonium bisulfate (kg/mol)
           98.07950E-03, & ! 4 - sulfuric acid (kg/mol)
           80.04344E-03, & ! 5 - ammonium nitrate (kg/mol) 
           12.01100E-03, & ! 6 - black carbon (kg/mol) 
           136.2400E-03, & ! 7 - particulate organic matter (kg/mol)
           58.44000E-03, & ! 8 - sea salt (kg/mol)
           100.0900E-03 /) ! 9 - mineral dust (kg/mol)
  !
  real, parameter :: wh2so4  = 98.073e-03 ! molecular weight of sulfuric acid (kg/mol)
  real, parameter :: wso4    = 96.058e-03 ! molecular weight of sulfate (kg/mol)
  real, parameter :: wno3    = 62.000e-03 ! molecular weight of no3 (kg/mol)
  real, parameter :: wnh3    = 17.030e-03 ! molecular weight of nh3 (kg/mol)
  real, parameter :: wnh4    = 18.040e-03 ! molecular weight of nh4 (kg/mol)
  real, parameter :: whno3   = 63.010e-03 ! molecular weight of hno3 (kg/mol)
  real, parameter :: ws      = 32.060e-03 ! molecular weight of s (kg/mol)
  real, parameter :: wamsul  = wh2so4+2.*wnh3 ! molecular weight of (nh4)2so4
  real, parameter :: wbc     = 12.011e-03 ! molecular weight of black carbon (kg/mol)
  real, parameter :: wsoap   = 136.24e-03 ! molecular weight of organic matter, mono terpene (kg/mol)
  real, parameter :: wcl     = 35.453e-03 ! molecular weight of chlorine (kg/mol)
  !
  !-----------------------------------------------------------------------
  !     * key array size parameters and other numerical parameters.
  !
  real, parameter :: drydn0=1.77E+03 !<
  integer :: isatr !<
  integer :: idrbm !<
  integer :: kext        = 0  !<
  integer :: kexts       = 0  !<
  integer :: kint        = 0  !<
  integer :: kints       = 0  !<
  integer :: isaert      = 0  !<
  integer :: isaext      = 0  !<
  integer :: isaextb     = 0  !<
  integer :: isaint      = 0  !<
  integer :: isaintb     = 0  !<
  integer :: iswett      = 0  !<
  integer :: iswext      = 0  !<
  integer :: iswint      = 0  !<
  integer :: kwext       = 0  !<
  integer :: kwint       = 0  !<
  integer :: ntracs      = 0  !<
  integer :: kextso4     = 0  !<
  integer :: kintso4     = 0  !<
  integer :: isextso4    = 0  !<
  integer :: isintso4    = 0  !<
  integer :: isextss     = 0  !<
  integer :: isintss     = 0  !<
  integer :: isextno3    = 0  !<
  integer :: isintno3    = 0  !<
  integer :: isextcl     = 0  !<
  integer :: isintcl     = 0  !<
  integer :: isextoc     = 0  !<
  integer :: isintoc     = 0  !<
  integer :: isextbc     = 0  !<
  integer :: isintbc     = 0  !<
  integer :: isextmd     = 0  !<
  integer :: isintmd     = 0  !<
  integer :: isextnh4    = 0  !<
  integer :: isintnh4    = 0  !<
  integer :: kextsac     = 0  !<
  integer :: kintsac     = 0  !<
  integer :: isextsac    = 0  !<
  integer :: isintsac    = 0  !<
  integer :: iso4s       = 0  !<
  integer :: isss        = 0  !<
  integer :: ino3s       = 0  !<
  integer :: icls        = 0  !<
  integer :: iocs        = 0  !<
  integer :: ibcs        = 0  !<
  integer :: imds        = 0  !<
  integer :: inh4s       = 0  !<
  integer :: isacs       = 0  !<
  integer :: kextss      = 0  !<
  integer :: kextno3     = 0  !<
  integer :: kextnh4     = 0  !<
  integer :: kextcl      = 0  !<
  integer :: kextoc      = 0  !<
  integer :: kextbc      = 0  !<
  integer :: kextmd      = 0  !<
  integer :: kintss      = 0  !<
  integer :: kintno3     = 0  !<
  integer :: kintnh4     = 0  !<
  integer :: kintcl      = 0  !<
  integer :: kintoc      = 0  !<
  integer :: kintbc      = 0  !<
  integer :: kintmd      = 0  !<
  integer :: iexkap      = 1  !<
  integer :: iinkap      = 1  !<
  integer :: insex       = 0  !<
  integer :: infex       = 0  !<
  integer :: imsex       = 0  !<
  integer :: imfex       = 0  !<
  integer :: insin       = 0  !<
  integer :: infin       = 0  !<
  integer :: jgs6        = 0  !<
  integer :: jgsp        = 0  !<
  integer :: jso2        = 0  !<
  integer :: jhno3       = 0  !<
  integer :: jnh3        = 0  !<
  integer :: jhpo        = 0  !<
  integer :: ngas        = 0  !<
  integer :: ngasgp      = 0  !<
  integer :: mh2so4      = 0  !<
  integer :: mhno3       = 0  !<
  integer :: mnh3        = 0  !<
  integer :: msoap       = 0  !<
  integer :: ntract      = 0  !<
  !
  !     * derived-type pla parameter arrays.
  !
  integer, allocatable, dimension(:) :: pigas !<
  integer, allocatable, dimension(:) :: pisltx !<
  integer, allocatable, dimension(:) :: pesltx !<
  integer, allocatable, dimension(:) :: pesltw !<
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
    integer :: is !<
    integer :: isi !<
    integer :: ism !<
    integer :: isn !<
  end type stextt
  type stext
    type(stextt), allocatable, dimension(:) :: isaer,iswet
  end type stext
  type(stext) :: sextf
  type stintt
    integer :: is !<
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
  integer, allocatable, dimension(:) :: iinnh4 !<
  integer, allocatable, dimension(:) :: iexnh4 !<
  integer, allocatable, dimension(:) :: itnh4 !<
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
  !     * parameters for empirical cdnc calculations.
  !
  real :: cdnc_fac = 60  !< scale factor for empirical CDNC calculation (can be overwritten by ap_cdnc_fac)
  real :: cdnc_exp = 0.2 !< exponent for empirical CDNC calculation (can be overwritten by ap_cdnc_exp)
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
