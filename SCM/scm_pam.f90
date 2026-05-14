program driver_pam
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     simple single column modelling framework based on idealized
  !     atmospheric conditions for driving pam.
  !
  !     history:
  !     --------
  !     * sep 26/2017 - k.vonsalzen   addition of aerosol code
  !     * jul 19/2017 - k.vonsalzen   completely rewritten. aerosol code was
  !     *                             removed and the code reconfigured to
  !     *                             better support use of aircraft data
  !     * may 7/2013  - k.vonsalzen   updated for i/o from netcdf and code
  !     *                             updates from canam4.3
  !     * feb 10/2010 - k.vonsalzen   updated for gcm15h; included
  !     *                             remaining parameterizations.
  !     * jan 15/2009 - k.vonsalzen   updated for gcm15g and new wet
  !     *                             deposition parameterization.
  !     * nov 27/2007 - k.vonsalzen   new, based on adiabatic parcel model.
  !
  !-----------------------------------------------------------------------
  !
  use fpdef            ! floating point precision information
  use runinfo          ! atmospheric properties and other information
  ! for general setup of scm simulation
  use psizes           ! contains dimensional parameters for
  ! driving atmospheric model
  use iodat            ! for input/output of model data
  use iodatif          ! contains i/o subroutine interface defitions
  use sdphys           ! physical constants
  use trcind, only : iso2,ihpo,igs6,igsp,idms,ihno3,inh3 ! gas-phase tracer indices
  !
  !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  use compar
  use sdparm
  use rdmod
  use duparm, only: nbins
  !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
  !
  !> >>> * INTERFACE * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  use pamdriv_mod, only : pamdriv
  use pamdiag_mod, only : pamdiag
  !< <<< * INTERFACE * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
  !
  implicit none
  !
  real :: aits
  real :: am3loads
  real :: co2_ppm
  real :: dsloads
  real :: dt
  real :: dts
  real :: fac
  real :: fdphi0s
  real :: fphis
  real :: fr3
  real :: frtime
  integer :: i
  integer :: ichk
  integer :: il
  integer :: il1
  integer :: il2
  integer :: ilev1
  integer :: ilga
  integer :: inits
  integer :: is
  integer :: isaintti
  integer :: isdiagi
  integer :: isdusti
  integer :: isub
  integer :: it
  integer :: itx
  integer :: ity
  integer :: iz
  integer :: j
  integer :: k
  integer :: kextti
  integer :: kintti
  integer :: l
  integer :: leva
  integer :: msgt
  integer :: mynode
  integer :: n
  integer :: nd
  integer :: nday
  integer :: ndtim
  integer :: nhr
  integer :: nlvl
  integer :: nlvl1
  integer :: nmin
  integer :: nsec
  integer :: nsiz
  integer :: nstp
  integer :: nstpo
  integer :: ntr
  integer :: nuact
  integer :: nucoa
  integer :: nupar
  integer :: nurad
  logical :: lsvdust
  logical :: radfrc
  logical :: rtstep
  real :: saverad
  real :: sicn_crt
  real :: ssloads
  real :: taul
  real :: taur
  real :: wso2
  real :: x55
  real :: x86
  real :: zdayl
  real :: zero
  real :: zref
  !
  !     * physical and chemical fields for driving atmospheric model.
  !
  real, allocatable, dimension(:,:)   :: dp !<
  real, allocatable, dimension(:,:)   :: zmratep !<
  real, allocatable, dimension(:,:)   :: zmlwc !<
  real, allocatable, dimension(:,:)   :: zfsnow !<
  real, allocatable, dimension(:,:)   :: zfrain !<
  real, allocatable, dimension(:,:)   :: zclf !<
  real, allocatable, dimension(:,:)   :: clrfr !<
  real, allocatable, dimension(:,:)   :: clrfs !<
  real, allocatable, dimension(:,:)   :: zfevap !<
  real, allocatable, dimension(:,:)   :: zfsubl !<
  real, allocatable, dimension(:,:)   :: zh !<
  real, allocatable, dimension(:,:)   :: zf !<
  real, allocatable, dimension(:,:)   :: ph !<
  real, allocatable, dimension(:,:)   :: pf !<
  real, allocatable, dimension(:,:)   :: throw !<
  real, allocatable, dimension(:,:)   :: qrow !<
  real, allocatable, dimension(:,:)   :: qtn !<
  real, allocatable, dimension(:,:)   :: hmn !<
  real, allocatable, dimension(:,:)   :: rhc !<
  real, allocatable, dimension(:,:)   :: wg !<
  real, allocatable, dimension(:,:)   :: wsub !<
  real, allocatable, dimension(:,:)   :: rhoc !<
  real, allocatable, dimension(:,:)   :: tfrow !<
  real, allocatable, dimension(:,:)   :: shtj !<
  real, allocatable, dimension(:,:)   :: shj !<
  real, allocatable, dimension(:,:)   :: dshj !<
  real, allocatable, dimension(:,:)   :: dpog !<
  real, allocatable, dimension(:,:)   :: bghpo !<
  real, allocatable, dimension(:,:)   :: taus !<
  real, allocatable, dimension(:,:)   :: tauop !<
  real, allocatable, dimension(:,:)   :: xburd !<
  real, allocatable, dimension(:,:)   :: tmpscl !<
  real, allocatable, dimension(:,:)   :: dprad !<
  real, allocatable, dimension(:,:)   :: taut !<
  real, allocatable, dimension(:,:)   :: tauq !<
  real, allocatable, dimension(:,:)   :: throwr !<
  real, allocatable, dimension(:,:)   :: qrowr !<
  real, allocatable, dimension(:,:)   :: rh !<
  real, allocatable, dimension(:,:)   :: qlwc !<
  real, allocatable, dimension(:,:)   :: qlwcr !<
  real, allocatable, dimension(:,:)   :: almx !<
  real, allocatable, dimension(:,:)   :: almc !<
  real, allocatable, dimension(:,:)   :: dtdt !<
  real, allocatable, dimension(:,:)   :: dqdt !<
  real, allocatable, dimension(:,:)   :: dqldt !<
  real, allocatable, dimension(:,:)   :: dudt !<
  real, allocatable, dimension(:,:)   :: urow !<
  real, allocatable, dimension(:,:)   :: vrow !<
  real, allocatable, dimension(:,:)   :: urowr !<
  real, allocatable, dimension(:,:)   :: taum !<
  real, allocatable, dimension(:,:)   :: rkm !<
  real, allocatable, dimension(:,:)   :: rkh !<
  real, allocatable, dimension(:,:)   :: ri !<
  real, allocatable, dimension(:,:)   :: dqndg !<
  real, allocatable, dimension(:,:)   :: dtndg !<
  real, allocatable, dimension(:,:)   :: dqvdf !<
  real, allocatable, dimension(:,:)   :: dtvdf !<
  real, allocatable, dimension(:,:)   :: dqadv !<
  real, allocatable, dimension(:,:)   :: dtadv !<
  real, allocatable, dimension(:,:)   :: perta !<
  real, allocatable, dimension(:,:)   :: perrv !<
  real, allocatable, dimension(:,:)   :: tvp !<
  real, allocatable, dimension(:,:)   :: beta !<
  real, allocatable, dimension(:,:)   :: radeqv !<
  real, allocatable, dimension(:,:)   :: tautr !<
  real, allocatable, dimension(:,:)   :: tauqr !<
  real, allocatable, dimension(:,:)   :: taumr !<
  real, allocatable, dimension(:,:)   :: qcwa !<
  real, allocatable, dimension(:,:)   :: radeqva !<
  real, allocatable, dimension(:,:)   :: zcdnrow !<
  real, allocatable, dimension(:,:)   :: cdnrow !<
  real, allocatable, dimension(:,:)   :: rhoa !< Air density \f$[kg/m^3]\f$
  real, allocatable, dimension(:,:)   :: dqphs !<
  real, allocatable, dimension(:,:)   :: dtphs !<
  real, allocatable, dimension(:,:)   :: zcdnpam !<
  real, allocatable, dimension(:)   :: flv !<
  real, allocatable, dimension(:)   :: ft !<
  real, allocatable, dimension(:)   :: ft1 !<
  real, allocatable, dimension(:,:) :: flvn !<
  real, allocatable, dimension(:,:) :: flvt !<
  real, allocatable, dimension(:,:) :: flvt1 !<
  real, allocatable, dimension(:,:) :: flvt2 !<
  real, allocatable, dimension(:,:) :: flv1t !<
  real, allocatable, dimension(:,:) :: flv1t1 !<
  real, allocatable, dimension(:,:,:)   :: flvtn !<
  real, allocatable, dimension(:,:,:)   :: flvt1n !<
  real, allocatable, dimension(:,:,:)   :: flvt1s !<
  real, allocatable, dimension(:) :: pcp !<
  real, allocatable, dimension(:) :: cdm !<
  real, allocatable, dimension(:) :: ustar !<
  real, allocatable, dimension(:) :: tg !<
  real, allocatable, dimension(:) :: thliqg !<
  real, allocatable, dimension(:) :: zo !<
  real, allocatable, dimension(:) :: zspda !<
  real, allocatable, dimension(:) :: qsens !<
  real, allocatable, dimension(:) :: qlat !<
  real, allocatable, dimension(:) :: zspd !<
  real, allocatable, dimension(:) :: pbltrow !<
  real, allocatable, dimension(:) :: pft !<
  real, allocatable, dimension(:) :: gtrow !<
  real, allocatable, dimension(:) :: pressg !<
  real, allocatable, dimension(:) :: atime !<
  real, allocatable, dimension(:) :: wgt !<
  real, allocatable, dimension(:,:,:) :: xrow !<
  real, allocatable, dimension(:,:,:) :: dxdt !<
  real, allocatable, dimension(:,:,:) :: taux !<
  real, allocatable, dimension(:,:,:) :: tauxr !<
  real :: fts
  !
  !     * other stuff.
  !
  integer*4 :: leng !<
  logical :: kmetout !<
  logical :: ktime1 !<
  character(len=50) :: cfile !<
  character(len=50) :: cfilb !<
  character(len=50) :: cfilr !<
  integer, parameter :: yspday=24*60*60 !< seconds per day
  integer, parameter :: ysphr=60*60 !< seconds per hour
  integer, parameter :: yspmin=60 !< seconds per minute
  real, parameter :: zcthr=.99 !<
  real, parameter :: spv=99999. !<
  real, parameter :: pi=3.1415926 !< pi
  real :: dec !< declination of the earth
  real :: doy !< current day of year
  real :: hr_angle !< hour angle
  real, allocatable, dimension(:) :: radj !< latitude in radians
  !
  !     * input/output file unit numbers.
  !
  data nupar /5 /
  !
  !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
  !
  real, allocatable, dimension(:,:,:) :: sfrcrol !<
  real, allocatable, dimension(:,:,:) :: xarow !<
  real, allocatable, dimension(:,:,:) :: xcrow !<
  real, allocatable, dimension(:,:,:) :: dxadt !<
  real, allocatable, dimension(:,:,:) :: dxcdt !<
  real, allocatable, dimension(:,:,:) :: xrowr !<
  real, allocatable, dimension(:,:,:) :: sfrcr !<
  real, allocatable, dimension(:,:,:) :: ghhso4row !<
  real, allocatable, dimension(:,:,:) :: gh2so4row !<
  real, allocatable, dimension(:,:,:) :: ghno3row !<
  real, allocatable, dimension(:,:,:) :: gnh4no3row !<
  real, allocatable, dimension(:) :: dmso !<
  real, allocatable, dimension(:) :: ddmsdt !<
  real, allocatable, dimension(:) :: cszrow !<
  real, allocatable, dimension(:) :: dox4row !<
  real, allocatable, dimension(:) :: doxdrow !<
  real, allocatable, dimension(:) :: noxdrow !<
  real, allocatable, dimension(:) :: dd4row !<
  real, allocatable, dimension(:) :: snorow !<
  real, allocatable, dimension(:) :: hmfnrow !<
  real, allocatable, dimension(:) :: zfor !<
  real, allocatable, dimension(:,:)   :: fluxmas !<
  real, allocatable, dimension(:,:)   :: sgpp !<
  real, allocatable, dimension(:,:)   :: ogpp !<
  real, allocatable, dimension(:,:)   :: docem1 !<
  real, allocatable, dimension(:,:)   :: docem2 !<
  real, allocatable, dimension(:,:)   :: docem3 !<
  real, allocatable, dimension(:,:)   :: docem4 !<
  real, allocatable, dimension(:,:)   :: dbcem1 !<
  real, allocatable, dimension(:,:)   :: dbcem2 !<
  real, allocatable, dimension(:,:)   :: dbcem3 !<
  real, allocatable, dimension(:,:)   :: dbcem4 !<
  real, allocatable, dimension(:,:)   :: dsuem1 !<
  real, allocatable, dimension(:,:)   :: dsuem2 !<
  real, allocatable, dimension(:,:)   :: dsuem3 !<
  real, allocatable, dimension(:,:)   :: dsuem4 !<
  real, allocatable, dimension(:,:)   :: so2em !<
  real, allocatable, dimension(:,:)   :: orgem !<
  real, allocatable, dimension(:,:)   :: nh3em !<
  real, allocatable, dimension(:,:)   :: hno3em !<
  real, allocatable, dimension(:,:)   :: o3row !<
  real, allocatable, dimension(:,:)   :: hno3row !<
  real, allocatable, dimension(:,:)   :: nh3row !<
  real, allocatable, dimension(:,:)   :: nh4row !<
  real, allocatable, dimension(:,:)   :: no3row !<
  real, allocatable, dimension(:,:)   :: ohrow !<
  real, allocatable, dimension(:,:)   :: ssldrow !<
  real, allocatable, dimension(:,:)   :: ressrow !<
  real, allocatable, dimension(:,:)   :: vessrow !<
  real, allocatable, dimension(:,:)   :: dsldrow !<
  real, allocatable, dimension(:,:)   :: vedsrow !<
  real, allocatable, dimension(:,:)   :: redsrow !<
  real, allocatable, dimension(:,:)   :: bcldrow !<
  real, allocatable, dimension(:,:)   :: vebcrow !<
  real, allocatable, dimension(:,:)   :: rebcrow !<
  real, allocatable, dimension(:,:)   :: ocldrow !<
  real, allocatable, dimension(:,:)   :: veocrow !<
  real, allocatable, dimension(:,:)   :: reocrow !<
  real, allocatable, dimension(:,:)   :: amldrow !<
  real, allocatable, dimension(:,:)   :: veamrow !<
  real, allocatable, dimension(:,:)   :: reamrow !<
  real, allocatable, dimension(:,:)   :: fr1row !<
  real, allocatable, dimension(:,:)   :: fr2row !<
  real, allocatable, dimension(:,:) :: cornrow !<
  real, allocatable, dimension(:,:) :: cormrow !<
  real, allocatable, dimension(:,:) :: rsn1row !<
  real, allocatable, dimension(:,:) :: rsm1row !<
  real, allocatable, dimension(:,:) :: rsn2row !<
  real, allocatable, dimension(:,:) :: rsm2row !<
  real, allocatable, dimension(:,:) :: rsn3row !<
  real, allocatable, dimension(:,:) :: rsm3row !<
  real, allocatable, dimension(:,:) :: so4load !<
  real, allocatable, dimension(:,:) :: bcyload !<
  real, allocatable, dimension(:,:) :: ocyload !<
  real, allocatable, dimension(:,:) :: bcoload !<
  real, allocatable, dimension(:,:) :: ocoload !<
  real, allocatable, dimension(:,:) :: reso4 !<
  real, allocatable, dimension(:,:) :: rebcy !<
  real, allocatable, dimension(:,:) :: reocy !<
  real, allocatable, dimension(:,:) :: veso4 !<
  real, allocatable, dimension(:,:) :: vebcy !<
  real, allocatable, dimension(:,:) :: veocy !<
  real, allocatable, dimension(:,:) :: aods !<
  real, allocatable, dimension(:,:) :: aod86 !<
  real, allocatable, dimension(:,:) :: mass !<
  real, allocatable, dimension(:,:) :: abss !<
  real, allocatable, dimension(:,:) :: exts !<
  real, allocatable, dimension(:,:) :: angstr !<
  real, allocatable, dimension(:) :: vrn1row !<
  real, allocatable, dimension(:) :: vrm1row !<
  real, allocatable, dimension(:) :: vrn2row !<
  real, allocatable, dimension(:) :: vrm2row !<
  real, allocatable, dimension(:) :: vrn3row !<
  real, allocatable, dimension(:) :: vrm3row !<
  real, allocatable, dimension(:) :: vncnrow !<
  real, allocatable, dimension(:) :: vasnrow !<
  real, allocatable, dimension(:) :: vscdrow !<
  real, allocatable, dimension(:) :: vgsprow !<
  real, allocatable, dimension(:,:) :: defxrow !<
  real, allocatable, dimension(:,:) :: defnrow !<
  real, allocatable, dimension(:,:) :: sdvlrow !<
  real, allocatable, dimension(:,:) :: sncnrow !<
  real, allocatable, dimension(:,:) :: ssunrow !<
  real, allocatable, dimension(:,:) :: scndrow !<
  real, allocatable, dimension(:,:) :: sgsprow !<
  real, allocatable, dimension(:,:) :: ccnrow !<
  real, allocatable, dimension(:,:) :: ccnerow !<
  real, allocatable, dimension(:,:) :: cc02row !<
  real, allocatable, dimension(:,:) :: cc04row !<
  real, allocatable, dimension(:,:) :: cc08row !<
  real, allocatable, dimension(:,:) :: cc16row !<
  real, allocatable, dimension(:,:) :: rcrirow !<
  real, allocatable, dimension(:,:) :: supsrow !<
  real, allocatable, dimension(:,:) :: henrrow !<
  real, allocatable, dimension(:,:) :: o3frrow !<
  real, allocatable, dimension(:,:) :: wparrow !<
  real, allocatable, dimension(:,:) :: ntrow !<
  real, allocatable, dimension(:,:) :: n20row !<
  real, allocatable, dimension(:,:) :: n50row !<
  real, allocatable, dimension(:,:) :: n100row !<
  real, allocatable, dimension(:,:) :: n200row !<
  real, allocatable, dimension(:,:) :: wtrow !<
  real, allocatable, dimension(:,:) :: w20row !<
  real, allocatable, dimension(:,:) :: w50row !<
  real, allocatable, dimension(:,:) :: w100row !<
  real, allocatable, dimension(:,:) :: w200row !<
  real, allocatable, dimension(:,:) :: acasrow !<
  real, allocatable, dimension(:,:) :: acoarow !<
  real, allocatable, dimension(:,:) :: acbcrow !<
  real, allocatable, dimension(:,:) :: acno3row !<
  real, allocatable, dimension(:,:) :: acnh4row !<
  real, allocatable, dimension(:,:) :: acssrow !<
  real, allocatable, dimension(:,:) :: acmdrow !<
  real, allocatable, dimension(:,:,:) :: acsltrow !<
  character(len=13), allocatable, dimension(:) :: acnamerow !<
  real, allocatable, dimension(:,:) :: h2o2frrow !<
  real, allocatable, dimension(:,:)   :: fcanrow !<
  real, allocatable, dimension(:) :: smfrac !<
  real, allocatable, dimension(:) :: fcs !<
  real, allocatable, dimension(:) :: fgs !<
  real, allocatable, dimension(:) :: fc !<
  real, allocatable, dimension(:) :: fg !<
  real, allocatable, dimension(:) :: zspdso !<
  real, allocatable, dimension(:) :: zspdsbs !<
  real, allocatable, dimension(:) :: cdml !<
  real, allocatable, dimension(:) :: cdmnl !<
  real, allocatable, dimension(:) :: flnd !<
  real, allocatable, dimension(:) :: focn !<
  real, allocatable, dimension(:) :: sicn !<
  real, allocatable, dimension(:) :: fcant !<
  real, allocatable, dimension(:) :: barefrac !<
  real, allocatable, dimension(:) :: bsfrac !<
  real, allocatable, dimension(:) :: pdsfrow !<
  real, allocatable, dimension(:) :: atau !<
  real, allocatable, dimension(:) :: ustarbs !<
  real, allocatable, dimension(:) :: fnrol !<
  real, allocatable, dimension(:) :: zfsh !<
  real, allocatable, dimension(:) :: suz0row !<
  real, allocatable, dimension(:) :: spotrow !<
  real, allocatable, dimension(:) :: st02row !<
  real, allocatable, dimension(:) :: st03row !<
  real, allocatable, dimension(:) :: st04row !<
  real, allocatable, dimension(:) :: st06row !<
  real, allocatable, dimension(:) :: st13row !<
  real, allocatable, dimension(:) :: st14row !<
  real, allocatable, dimension(:) :: st15row !<
  real, allocatable, dimension(:) :: st16row !<
  real, allocatable, dimension(:) :: st17row !<
  real, allocatable, dimension(:,:,:) :: sdnurow !<
  real, allocatable, dimension(:,:,:) :: sdmarow !<
  real, allocatable, dimension(:,:,:) :: sdacrow !<
  real, allocatable, dimension(:,:,:) :: sdcorow !<
  real, allocatable, dimension(:,:,:) :: sssnrow !<
  real, allocatable, dimension(:,:,:) :: smdnrow !<
  real, allocatable, dimension(:,:,:) :: sianrow !<
  real, allocatable, dimension(:,:,:) :: sssmrow !<
  real, allocatable, dimension(:,:,:) :: smdmrow !<
  real, allocatable, dimension(:,:,:) :: sewmrow !<
  real, allocatable, dimension(:,:,:) :: ssumrow !<
  real, allocatable, dimension(:,:,:) :: socmrow !<
  real, allocatable, dimension(:,:,:) :: sbcmrow !<
  real, allocatable, dimension(:,:,:) :: siwmrow !<
  !
  real, allocatable, dimension(:,:,:) :: sdnurox !<
  real, allocatable, dimension(:,:,:) :: sdmarox !<
  real, allocatable, dimension(:,:,:) :: sdacrox !<
  real, allocatable, dimension(:,:,:) :: sdcorox !<
  real, allocatable, dimension(:,:,:) :: sssnrox !<
  real, allocatable, dimension(:,:,:) :: smdnrox !<
  real, allocatable, dimension(:,:,:) :: sianrox !<
  real, allocatable, dimension(:,:,:) :: sssmrox !<
  real, allocatable, dimension(:,:,:) :: smdmrox !<
  real, allocatable, dimension(:,:,:) :: sewmrox !<
  real, allocatable, dimension(:,:,:) :: ssumrox !<
  real, allocatable, dimension(:,:,:) :: socmrox !<
  real, allocatable, dimension(:,:,:) :: sbcmrox !<
  real, allocatable, dimension(:,:,:) :: siwmrox !<
  !
  real, allocatable, dimension(:) :: tnssrow !<
  real, allocatable, dimension(:) :: tnmdrow !<
  real, allocatable, dimension(:) :: tniarow !<
  real, allocatable, dimension(:) :: tmssrow !<
  real, allocatable, dimension(:) :: tmmdrow !<
  real, allocatable, dimension(:) :: tmocrow !<
  real, allocatable, dimension(:) :: tmbcrow !<
  real, allocatable, dimension(:) :: tmsprow !<
  real, allocatable, dimension(:,:) :: snssrow !<
  real, allocatable, dimension(:,:) :: snmdrow !<
  real, allocatable, dimension(:,:) :: sniarow !<
  real, allocatable, dimension(:,:) :: smssrow !<
  real, allocatable, dimension(:,:) :: smmdrow !<
  real, allocatable, dimension(:,:) :: smocrow !<
  real, allocatable, dimension(:,:) :: smbcrow !<
  real, allocatable, dimension(:,:) :: smsprow !<
  real, allocatable, dimension(:,:) :: siwhrow !<
  real, allocatable, dimension(:,:) :: sewhrow !<
  real, allocatable, dimension(:,:) :: pm25row !<
  real, allocatable, dimension(:,:) :: pm10row !<
  real, allocatable, dimension(:,:) :: dm25row !<
  real, allocatable, dimension(:,:) :: dm10row !<
  real, allocatable, dimension(:) :: voaerow !<
  real, allocatable, dimension(:) :: vbcerow !<
  real, allocatable, dimension(:) :: vaserow !<
  real, allocatable, dimension(:) :: vmderow !<
  real, allocatable, dimension(:) :: vsserow !<
  real, allocatable, dimension(:) :: voawrow !<
  real, allocatable, dimension(:) :: vbcwrow !<
  real, allocatable, dimension(:) :: vaswrow !<
  real, allocatable, dimension(:) :: vmdwrow !<
  real, allocatable, dimension(:) :: vsswrow !<
  real, allocatable, dimension(:) :: voadrow !<
  real, allocatable, dimension(:) :: vbcdrow !<
  real, allocatable, dimension(:) :: vasdrow !<
  real, allocatable, dimension(:) :: vmddrow !<
  real, allocatable, dimension(:) :: vssdrow !<
  real, allocatable, dimension(:) :: voagrow !<
  real, allocatable, dimension(:) :: vbcgrow !<
  real, allocatable, dimension(:) :: vasgrow !<
  real, allocatable, dimension(:) :: vmdgrow !<
  real, allocatable, dimension(:) :: vssgrow !<
  real, allocatable, dimension(:) :: vasirow !<
  real, allocatable, dimension(:) :: vas1row !<
  real, allocatable, dimension(:) :: vas2row !<
  real, allocatable, dimension(:) :: vas3row !<
  real, allocatable, dimension(:) :: vccnrow !<
  real, allocatable, dimension(:) :: vcnerow !<
  real, allocatable, dimension(:,:) :: dmacrow !<
  real, allocatable, dimension(:,:) :: dmcorow !<
  real, allocatable, dimension(:,:) :: dnacrow !<
  real, allocatable, dimension(:,:) :: dncorow !<
  real, allocatable, dimension(:) :: dmskrow !<
  real, allocatable, dimension(:) :: defarow !<
  real, allocatable, dimension(:) :: defcrow !<
  real, allocatable, dimension(:) :: defzrow !<
  real, allocatable, dimension(:,:) :: bcicrow !<
  real, allocatable, dimension(:) :: depbrol !<
  real, allocatable, dimension(:,:) :: sulifrc !<
  real, allocatable, dimension(:,:) :: rsuifrc !<
  real, allocatable, dimension(:,:) :: vsuifrc !<
  real, allocatable, dimension(:,:) :: f1sufrc !<
  real, allocatable, dimension(:,:) :: f2sufrc !<
  real, allocatable, dimension(:,:) :: bclifrc !<
  real, allocatable, dimension(:,:) :: rbcifrc !<
  real, allocatable, dimension(:,:) :: vbcifrc !<
  real, allocatable, dimension(:,:) :: f1bcfrc !<
  real, allocatable, dimension(:,:) :: f2bcfrc !<
  real, allocatable, dimension(:,:) :: oclifrc !<
  real, allocatable, dimension(:,:) :: rocifrc !<
  real, allocatable, dimension(:,:) :: vocifrc !<
  real, allocatable, dimension(:,:) :: f1ocfrc !<
  real, allocatable, dimension(:,:) :: f2ocfrc !<
  real, allocatable, dimension(:,:,:) :: xfrcrow !<
  real, allocatable, dimension(:) :: voabrd !<
  real, allocatable, dimension(:) :: vbcbrd !<
  real, allocatable, dimension(:) :: vasbrd !<
  real, allocatable, dimension(:) :: vmdbrd !<
  real, allocatable, dimension(:) :: vssbrd !<
  real, allocatable, dimension(:) :: vmdn !<
  real, allocatable, dimension(:) :: vssn !<
  real, allocatable, dimension(:) :: vinn !<
  real, allocatable, dimension(:) :: cldt !<
  real, allocatable, dimension(:) :: rmu !<
  real, allocatable, dimension(:,:) :: coacnc !<
  real, allocatable, dimension(:,:) :: cbccnc !<
  real, allocatable, dimension(:,:) :: cascnc !<
  real, allocatable, dimension(:,:) :: cno3cnc !<
  real, allocatable, dimension(:,:) :: cnh4cnc !<
  real, allocatable, dimension(:,:) :: cmdcnc !<
  real, allocatable, dimension(:,:) :: csscnc !<
  real, allocatable, dimension(:,:) :: cmdn !<
  real, allocatable, dimension(:,:) :: cssn !<
  real, allocatable, dimension(:,:) :: cinn !<
  real, allocatable, dimension(:,:) :: chno3cnc !<
  real, allocatable, dimension(:,:) :: cnh3cnc !<
  real, allocatable, dimension(:,:) :: ch2so4cnc !<
  real, allocatable, dimension(:,:) :: csoapcnc !<
  real, allocatable, dimension(:,:) :: pevdrm !<
  real, allocatable, dimension(:,:) :: pevdrn !<
  real, allocatable, dimension(:,:) :: pivdrm !<
  real, allocatable, dimension(:,:) :: pivdrn !<
  real, allocatable, dimension(:) :: tmin !<
  !
  real, allocatable, dimension(:) :: vbcerox
  real, allocatable, dimension(:) :: voaerox
  real, allocatable, dimension(:) :: vaserox
  real, allocatable, dimension(:) :: vsserox
  real, allocatable, dimension(:) :: vmderox
  real, allocatable, dimension(:) :: vbcwrox
  real, allocatable, dimension(:) :: voawrox
  real, allocatable, dimension(:) :: vaswrox
  real, allocatable, dimension(:) :: vsswrox
  real, allocatable, dimension(:) :: vmdwrox
  real, allocatable, dimension(:) :: vbcgrox
  real, allocatable, dimension(:) :: voagrox
  real, allocatable, dimension(:) :: vasgrox
  real, allocatable, dimension(:) :: vssgrox
  real, allocatable, dimension(:) :: vmdgrox
  real, allocatable, dimension(:) :: vbcdrox
  real, allocatable, dimension(:) :: voadrox
  real, allocatable, dimension(:) :: vasdrox
  real, allocatable, dimension(:) :: vssdrox
  real, allocatable, dimension(:) :: vmddrox
  !
  real, allocatable, dimension(:,:) :: acasrox
  real, allocatable, dimension(:,:) :: acoarox
  real, allocatable, dimension(:,:) :: acbcrox
  real, allocatable, dimension(:,:) :: acno3rox
  real, allocatable, dimension(:,:) :: acnh4rox
  real, allocatable, dimension(:,:) :: acssrox 
  real, allocatable, dimension(:,:) :: acmdrox
  real, allocatable, dimension(:,:,:) :: acsltrox
  real, allocatable, dimension(:,:) :: ntrox 
  real, allocatable, dimension(:,:) :: n20rox
  real, allocatable, dimension(:,:) :: n50rox
  real, allocatable, dimension(:,:) :: n100rox
  real, allocatable, dimension(:,:) :: n200rox
  real, allocatable, dimension(:,:) :: wtrox
  real, allocatable, dimension(:,:) :: w20rox
  real, allocatable, dimension(:,:) :: w50rox
  real, allocatable, dimension(:,:) :: w100rox
  real, allocatable, dimension(:,:) :: w200rox
  real, allocatable, dimension(:,:) :: cc02rox
  real, allocatable, dimension(:,:) :: cc04rox
  real, allocatable, dimension(:,:) :: cc08rox
  real, allocatable, dimension(:,:) :: cc16rox
  real, allocatable, dimension(:,:) :: ssunrox
  real, allocatable, dimension(:) :: vasirox
  real, allocatable, dimension(:) :: vas1rox
  real, allocatable, dimension(:) :: vas2rox
  real, allocatable, dimension(:) :: vas3rox
  !
  !     * fields used for i/o for pla.
  !
  real, dimension(isdnum) :: radc !<
  real, allocatable, dimension(:,:,:) :: oednrow !<
  real, allocatable, dimension(:,:,:) :: oercrow !<
  real, allocatable, dimension(:,:) :: oidnrow !<
  real, allocatable, dimension(:,:) :: oircrow !<
  real, allocatable, dimension(:,:) :: svvbrow !<
  real, allocatable, dimension(:,:) :: svmbrow !<
  real, allocatable, dimension(:,:) :: svcbrow !<
  real, allocatable, dimension(:,:,:) :: devbrow !<
  real, allocatable, dimension(:,:,:) :: dembrow !<
  real, allocatable, dimension(:,:,:) :: decbrow !<
  real, allocatable, dimension(:,:) :: divbrow !<
  real, allocatable, dimension(:,:) :: dimbrow !<
  real, allocatable, dimension(:,:) :: dicbrow !<
  real, allocatable, dimension(:,:,:) :: revbrow !<
  real, allocatable, dimension(:,:,:) :: rembrow !<
  real, allocatable, dimension(:,:,:) :: recbrow !<
  real, allocatable, dimension(:,:) :: rivbrow !<
  real, allocatable, dimension(:,:) :: rimbrow !<
  real, allocatable, dimension(:,:) :: ricbrow !<
  !
  !     * radiation-related fields.
  !
  real, allocatable, dimension(:,:,:) :: exta !<
  real, allocatable, dimension(:,:,:) :: exoma !<
  real, allocatable, dimension(:,:,:) :: exomga !<
  real, allocatable, dimension(:,:,:) :: fa !<
  real, allocatable, dimension(:,:,:) :: absa !<
  real, allocatable, dimension(:,:,:) :: taua055 !<
  real, allocatable, dimension(:,:,:) :: taua086 !<
  real, allocatable, dimension(:,:,:) :: absa055 !<
  real, allocatable, dimension(:,:) :: aext055 !<
  real, allocatable, dimension(:,:) :: aext086 !<
  real, allocatable, dimension(:,:) :: sext055 !<
  real, allocatable, dimension(:,:) :: sext086 !<
  real, allocatable, dimension(:,:) :: sssa055 !<
  real, allocatable, dimension(:,:) :: dext055 !<
  real, allocatable, dimension(:,:) :: dext086 !<
  real, allocatable, dimension(:,:) :: dssa055 !<
  !
  !     * parameters.
  !
  logical :: kcoagd !<
  logical :: kactd !<
  logical :: krad !<
  logical, parameter :: kcdnc = .true. !<
  logical, parameter :: knitrate=.false.
  integer :: iaindt !< First index for PLA/PAM tracers
  integer, allocatable, dimension(:) :: iainda !< Tracer index array
  integer, allocatable, dimension(:) :: iaind !< Aerosol tracer index array
  integer, allocatable, dimension(:) :: itrwet !< Flags to enable wet deposition

  !
  !     * input/output file unit numbers.
  !
  data nucoa /77/
  data nuact /78/
  data nurad /79/
  !
  !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
  !-----------------------------------------------------------------------
  !     * open file that contains basic information about
  !     * air properties.
  !
  open(nupar,file='PARAM')
  !
  ! Set timing parameters (initialized in the compar_mod module)
!  icfrq   = icfrq * pamfq
  !
  !-----------------------------------------------------------------------
  !     * read in basic information about simulation.
  !
  modl%pltfq=1
  modl%taux=0.
  modl%tauq=0.
  modl%taut=0.
  modl%taum=0.
  modl%trax=0
  modl%traq=0
  modl%trat=0
  modl%trup=0
  modl%nugvd=spv
  modl%cdn=-spv
  modl%cdnn=-spv
  modl%zref=-spv
  modl%case=2   ! default autoconversion parameterization is wood
    modl%lat=0.   ! latitude, default is equator, units are  degrees from -90 (south pole) to 90 (north pole)
    modl%sdoy=1.  ! day of year
    read(nupar,nml=modnml)
    rewind(nupar)
    !
    !-----------------------------------------------------------------------
    !     * read files and field dimensions for boundary conditions and
    !     * restart fields, including meteorology, emissions and initial
    !     * tracer mixing ratios.
    !
    cfile=trim(modl%runname)
    cfilb=trim(trim(cfile)//'_bnd')
    cfilr=trim(trim(cfile)//'_tini')
    !
    !     * read and set field dimensions.
    !
    if (modl%pltfq /= 1) then
      ktime1=.true.
    else
      ktime1=.false.
    end if
    ntrac=1
    !
    !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    !
    call rdncdima(cfilb,cfilr,nlvl,nlvl1,nstp,isdiagi,ntr, &
                    kextti,kintti,isaintti,isdusti,ktime1)
    kintt=kintti
    ntrac=ntr
    !
    !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    !
    nstpo=0
    do it=1,nstp
      if (mod(it+modl%pltfq-1,modl%pltfq) == 0) nstpo=nstpo+1
    end do
    if (ktime1) then
      allocate(atime(nstpo))
      call setncdim(nstpo,ndim)
    end if
    !
    !     * check dimensions.
    !
    if (nstp <= 2) call xit('MAIN',-1)
    if (modl%pltfq < 1 .or. modl%pltfq > nstp) call wrn('MAIN',-2)
    !
    !     * initialize netcdf i/o fields to save the model data.
    !
    call initio(ktime1,.true.)
    !
    !     * read boundary conditions and restart data from the files
    !     * and save in netcdf i/o fields as specified in the io lists.
    !
    call rdncdat(cfilb)
    call rdncdatrs(cfilr)
    !
    !-----------------------------------------------------------------------
    !     * grid dimensions and other model parameters.
    !
    ilev=nlvl        ! number of vertical grid cells for atmosphere
    ilg=1            ! number of horizontal grid cells for atmosphere
    !
    ilev1=nlvl1
    levs=ilev
    il1=1
    il2=1
    msgt=0
    !
    mynode = 0
    !-----------------------------------------------------------------------
    !     * get scalar input fields supplied in file with boundary conditions.
    !
    call r0dfld('delt',dt)
    if (nint(dt-yna) == 0) call xit('MAIN',-3)
    !
    !     * switches for diagnostic output.
    !
    kmetout=.true.
    !
    !-----------------------------------------------------------------------
    !     * allocate memory.
    !
    allocate(zh     (ilg,ilev))
    allocate(zf     (ilg,ilev))
    allocate(rhc    (ilg,ilev))
    allocate(rh     (ilg,ilev))
    allocate(rhoc   (ilg,ilev))
    allocate(wsub   (ilg,ilev))
    allocate(wg     (ilg,ilev))
    allocate(ph     (ilg,ilev))
    allocate(pf     (ilg,ilev))
    allocate(dp     (ilg,ilev))
    allocate(dprad  (ilg,ilev))
    allocate(throw  (ilg,ilev))
    allocate(throwr (ilg,ilev))
    allocate(urow   (ilg,ilev))
    allocate(vrow   (ilg,ilev))
    allocate(urowr  (ilg,ilev))
    allocate(tfrow  (ilg,ilev))
    allocate(qrow   (ilg,ilev))
    allocate(qrowr  (ilg,ilev))
    allocate(qlwc   (ilg,ilev))
    allocate(qlwcr  (ilg,ilev))
    allocate(qtn    (ilg,ilev))
    allocate(hmn    (ilg,ilev))
    allocate(zmratep(ilg,ilev))
    allocate(zmlwc  (ilg,ilev))
    allocate(zfsnow (ilg,ilev))
    allocate(zfrain (ilg,ilev))
    allocate(zclf   (ilg,ilev))
    allocate(beta   (ilg,ilev))
    allocate(radeqv (ilg,ilev))
    allocate(radeqva(ilg,ilev))
    allocate(clrfr  (ilg,ilev))
    allocate(clrfs  (ilg,ilev))
    allocate(zfevap (ilg,ilev))
    allocate(zfsubl (ilg,ilev))
    allocate(shtj   (ilg,ilev+1))
    allocate(shj    (ilg,ilev))
    allocate(dshj   (ilg,ilev))
    allocate(dpog   (ilg,ilev))
    allocate(taut   (ilg,ilev))
    allocate(tauq   (ilg,ilev))
    allocate(taum   (ilg,ilev))
    allocate(tautr  (ilg,ilev))
    allocate(tauqr  (ilg,ilev))
    allocate(taumr  (ilg,ilev))
    allocate(almx   (ilg,ilev))
    allocate(almc   (ilg,ilev))
    allocate(tvp    (ilg,ilev))
    allocate(dtdt   (ilg,ilev))
    allocate(dqdt   (ilg,ilev))
    allocate(dqldt  (ilg,ilev))
    allocate(dudt   (ilg,ilev))
    allocate(rkh    (ilg,ilev))
    allocate(rkm    (ilg,ilev))
    allocate(ri     (ilg,ilev))
    allocate(dqndg  (ilg,ilev))
    allocate(dtndg  (ilg,ilev))
    allocate(dqvdf  (ilg,ilev))
    allocate(dtvdf  (ilg,ilev))
    allocate(dqadv  (ilg,ilev))
    allocate(dtadv  (ilg,ilev))
    allocate(dqphs  (ilg,ilev))
    allocate(dtphs  (ilg,ilev))
    allocate(pcp    (ilg))
    allocate(cdm    (ilg))
    allocate(ustar  (ilg))
    allocate(tg     (ilg))
    allocate(thliqg (ilg))
    allocate(zo     (ilg))
    allocate(qsens  (ilg))
    allocate(qlat   (ilg))
    allocate(perta  (ilg,ilev))
    allocate(perrv  (ilg,ilev))
    allocate(wgt    (ilg))
    !
    allocate(zcdnrow(ilg,ilev))
    allocate(cdnrow(ilg,ilev))
    allocate(rhoa(ilg,ilev))
    allocate(qcwa(ilg,ilev))
    !
    allocate(flv(ilev))
    allocate(ft(nstp))
    allocate(ft1(nstpo))
    allocate(flvn(ilev,ntrac))
    allocate(flv1t(ilev1,nstp))
    allocate(flv1t1(ilev1,nstpo))
    allocate(flvt(ilev,nstp))
    allocate(flvt1(ilev,nstpo))
    allocate(flvt2(ilev+1,nstpo))
    allocate(flvtn(ilev,nstp,ntrac))
    allocate(flvt1n(ilev,nstpo,ntrac))
    !
    allocate(zspda  (ilg))
    allocate(zspd   (ilg))
    allocate(pbltrow(ilg))
    allocate(pft    (ilg))
    !
    allocate(gtrow  (ilg))
    allocate(pressg (ilg))
    !
    !     * tracers.
    !
    allocate(xrow   (ilg,ilev,ntrac))
    allocate(dxdt   (ilg,ilev,ntrac))
    !
    !-----------------------------------------------------------------------
    !     * height of vertical levels, grid cell interfaces, and surface
    !     * from input data (assumed to be time-invariant here).
    !
    ichk=0
    do nd=1,ndim
      if (dim(nd)%name(1:6)=='level ' ) then
        ichk=ichk+1
        do iz=1,ilev
          zh(:,iz)=dim(nd)%val(iz)
        end do
      else if (dim(nd)%name(1:7)=='level1 ' ) then
        ichk=ichk+1
        do iz=1,ilev
          zf(:,iz)=dim(nd)%val(iz+1)
        end do
      end if
    end do
    if (ichk /= 2) call xit('MAIN',-4)
    !
    !-----------------------------------------------------------------------
    !     * read initial prognostic fields from restart file.
    !
    call r0dfldrs('tstep',aits)
    inits=aits
    call r0dfldrs('ustar',ustar(1))
    call r1dfldrs('ua',urow(1,1),ilev)
    call r1dfldrs('ta',throw(1,1),ilev)
    call r1dfldrs('rv',qrow(1,1),ilev)
    call r1dfldrs('rl',qlwc(1,1),ilev)
    call r1dfldrs('clf',zclf(1,1),ilev)
    call r1dfldrs('cldnc',zcdnrow(1,1),ilev)
    call r1dfldrs('ri',ri(1,1),ilev)
    call r0dfldrs('indpbl',pbltrow(1))
    !
    !-----------------------------------------------------------------------
    !     * lower bound on cloud droplet number concentration.
    !
    zcdnrow=max(zcdnrow,1.e+06)
    !
    !     * nudging time scales for tracers, temperature, and moisture.
    !
    allocate(taux (ilg,ilev,ntrac))
    allocate(tauxr(ilg,ilev,ntrac))
    taur=60.*60.*24.
    tauxr=0.
    tautr=0.
    tauqr=0.
    taumr=0.
    !
    zref=modl%nugalt
    !      do iz=1,ilev
    !        if ( zh(1,iz) <= zref) then
    !          fact=taur*erf((zref-zh(1,iz))/modl%nugvd)
    !! !!
    !          tauxr(:,iz,:)=modl%taux*fact
    !          tautr(:,iz)=modl%taut*fact
    !          tauqr(:,iz)=modl%tauq*fact
    !          taumr(:,iz)=modl%taum*fact
    !        end if
    !      end do
    do iz=1,ilev
      if (zh(1,iz) <= modl%nugalt &
          .and. zh(1,iz) > modl%nugalt-modl%nugvd) then
        tauxr(:,iz,:)=modl%taux
        tautr(:,iz)=modl%taut
        tauqr(:,iz)=modl%tauq
        taumr(:,iz)=modl%taum
      end if
    end do
    !
    !     * prognostic results below lowest level of aircraft flight profile.
    !
    if (abs(modl%zref + spv) > 0.001) then
      zref=modl%zref
    else
      zref=0.
    end if
    taul=1.e+20
    do iz=1,ilev
      if (zh(1,iz) < zref) then
        tauxr(:,iz,:)=taul
        tautr(:,iz)=taul
        tauqr(:,iz)=taul
        taumr(:,iz)=taul
      end if
    end do
    !
    !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    !     * check dimensions.
    !
    if (kextt   /= kextti) call xit('MAIN',-5)
    if (kintt   /= kintti) call xit('MAIN',-6)
    if (isaintt /= isaintti) call xit('MAIN',-8)
    if (isdiag  /= isdiagi) call xit('MAIN',-9)
    if (isdust  /= isdusti) call xit('MAIN',-10)
    !
    !     * numerical and other constants in aerosol parameterizations.
    !
    lsvdust=.false.             ! flag for turning on/off extra diagnostic fields for dust
    radfrc=.false.              ! flag for calculation of radiative forcings
    saverad=1./real(modl%pltfq) ! saving interval for accumulated output variables
    rtstep=.true.               ! Flag for enabling diagnostics needed for radiative transfer
    !
    !     * define critical threshold of sea-ice concentration above which
    !     * grid point is considered to be sea-ice.
    !
    sicn_crt=0.15
    !
    !     * lower bound on tracer mixing ratios.
    !
    allocate(tmin(ntrac))
    tmin=0.
    !
    !     * get scalar input fields supplied in file with boundary conditions.
    !
    call r0dfld('rvco2',co2_ppm)
    !
    !-----------------------------------------------------------------------
    !     * tracer information for driving model.
    !
    allocate(iainda(ntrac))
    allocate(itrwet(ntrac))
    call trinfo(ntracp,iainda,iaindt,itrwet,ntrac,knitrate,mynode)
    !
    !     * allocate and initialize array for aerosol tracer indices.
    !
    if ( .not.allocated(iaind) ) allocate(iaind(ntracp))
    do n=1,ntracp
      iaind(n)=iainda(n)
    end do
    !
    ! Calculate inputs for dust emission
    call duinit()
    !
    !-----------------------------------------------------------------------
    !     * read and save parameters for individual aerosol chemical types.
    !
    call sdread(nupar)
    !
    !     * initialize basic aerosol properties and set up pla calculations.
    !
    inquire(file="COAGDAT",exist=kcoagd)
    if ( .not.kcoagd) then
      call xit('MAIN',-13)
    end if
    open(nucoa,file='COAGDAT')
    inquire(file="ACTDAT1",exist=kactd)
    if ( .not.kactd) then
      call xit('MAIN',-14)
    end if
    open(nuact,file='ACTDAT1',recl=4000)
    write(6,'(A41)') 'INITIALIZATION OF BASIC PLA PARAMETERS...'
    call sdconf(nucoa,mynode)
    call sdpemi
    write(6,'(A39)') 'INITIALIZATION OF CLOUD MICROPHYSICS...'
    call scconf
    call cnconf(nuact)
    write(6,'(A30)') 'INITIALIZATION OF RADIATION...'
    inquire(file="SSDAT",exist=krad)
    if ( .not.krad) then
      call xit('MAIN',-16)
    end if
    open(nurad,file='SSDAT')
    call rdconf(nurad)
    !
    !     * check if the number of fields to save results for externally
    !     * mixed types of aerosol are sufficient.
    !
    if (kextt < kext .or. kintt < kint .or. isaintt < isaint) then
      call xit('MAIN',-17)
    end if
    !
    !     * switches for diagnostic output.
    !
    kxtra1=.true.
    kxtra2=.true.
    !
    !-----------------------------------------------------------------------
    !     * dimensions and arrays for output of aerosol size distributions.
    !
    if (kxtra2) then
      nsiz=isdnum
      call diagsdw(fphis,fdphi0s)
      do is=1,isdnum
        radc(is)=fphis+fdphi0s*(.5+real(is-1))
      end do
      call w1ddim('raddry',radc,isdnum)
    end if
    !
    !-----------------------------------------------------------------------
    !     * allocate memory.
    !
    allocate(xrowr  (ilg,ilev,ntrac))
    allocate(flvt1s (ilev,nstpo,isdnum))
    allocate(xarow  (ilg,ilev,ntrac))
    allocate(xcrow  (ilg,ilev,ntrac))
    allocate(dxadt  (ilg,ilev,ntrac))
    allocate(dxcdt  (ilg,ilev,ntrac))
    allocate(sfrcrol(ilg,ilev,ntrac))
    allocate(sfrcr  (ilg,ilev,ntrac))
    allocate(ghhso4row(ilg,ilev,isaintt))
    allocate(gh2so4row(ilg,ilev,isaintt))
    allocate(ghno3row(ilg,ilev,isaintt))
    allocate(gnh4no3row(ilg,ilev,isaintt))
    allocate(zcdnpam(ilg,ilev))
    allocate(tmpscl (ilg,ilev))
    allocate(fluxmas(ilg,nbins))
    allocate(sgpp   (ilg,ilev))
    allocate(ogpp   (ilg,ilev))
    allocate(docem1 (ilg,ilev))
    allocate(docem2 (ilg,ilev))
    allocate(docem3 (ilg,ilev))
    allocate(docem4 (ilg,ilev))
    allocate(dbcem1 (ilg,ilev))
    allocate(dbcem2 (ilg,ilev))
    allocate(dbcem3 (ilg,ilev))
    allocate(dbcem4 (ilg,ilev))
    allocate(dsuem1 (ilg,ilev))
    allocate(dsuem2 (ilg,ilev))
    allocate(dsuem3 (ilg,ilev))
    allocate(dsuem4 (ilg,ilev))
    allocate(so2em  (ilg,ilev))
    allocate(orgem  (ilg,ilev))
    allocate(nh3em  (ilg,ilev))
    allocate(hno3em (ilg,ilev))
    allocate(o3row  (ilg,ilev))
    allocate(ohrow  (ilg,ilev))
    allocate(no3row (ilg,ilev))
    allocate(hno3row(ilg,ilev))
    allocate(nh3row (ilg,ilev))
    allocate(nh4row (ilg,ilev))
    allocate(bghpo  (ilg,ilev))
    allocate(ssldrow(ilg,ilev))
    allocate(ressrow(ilg,ilev))
    allocate(vessrow(ilg,ilev))
    allocate(dsldrow(ilg,ilev))
    allocate(redsrow(ilg,ilev))
    allocate(vedsrow(ilg,ilev))
    allocate(bcldrow(ilg,ilev))
    allocate(rebcrow(ilg,ilev))
    allocate(vebcrow(ilg,ilev))
    allocate(ocldrow(ilg,ilev))
    allocate(reocrow(ilg,ilev))
    allocate(veocrow(ilg,ilev))
    allocate(amldrow(ilg,ilev))
    allocate(reamrow(ilg,ilev))
    allocate(veamrow(ilg,ilev))
    allocate(fr1row (ilg,ilev))
    allocate(fr2row (ilg,ilev))
    allocate(sulifrc(ilg,ilev))
    allocate(rsuifrc(ilg,ilev))
    allocate(vsuifrc(ilg,ilev))
    allocate(f1sufrc(ilg,ilev))
    allocate(f2sufrc(ilg,ilev))
    allocate(bclifrc(ilg,ilev))
    allocate(rbcifrc(ilg,ilev))
    allocate(vbcifrc(ilg,ilev))
    allocate(f1bcfrc(ilg,ilev))
    allocate(f2bcfrc(ilg,ilev))
    allocate(oclifrc(ilg,ilev))
    allocate(rocifrc(ilg,ilev))
    allocate(vocifrc(ilg,ilev))
    allocate(f1ocfrc(ilg,ilev))
    allocate(f2ocfrc(ilg,ilev))
    allocate(xfrcrow(ilg,ilev,3))
    allocate(bcicrow(ilg,ilev))
    allocate(cbccnc (ilg,ilev))
    allocate(coacnc (ilg,ilev))
    allocate(cascnc (ilg,ilev))
    allocate(cno3cnc(ilg,ilev))
    allocate(cnh4cnc(ilg,ilev))
    allocate(csscnc (ilg,ilev))
    allocate(cmdcnc (ilg,ilev))
    allocate(cmdn   (ilg,ilev))
    allocate(cssn   (ilg,ilev))
    allocate(cinn   (ilg,ilev))
    allocate(chno3cnc(ilg,ilev))
    allocate(cnh3cnc (ilg,ilev))
    allocate(ch2so4cnc(ilg,ilev))
    allocate(csoapcnc(ilg,ilev))
    allocate(pevdrm (ilg,isaext))
    allocate(pevdrn (ilg,isaext))
    allocate(pivdrm (ilg,isaint))
    allocate(pivdrn (ilg,isaint))
    allocate(xburd  (ilg,ntrac))
    allocate(mass   (ilg,6))
    allocate(abss   (ilg,6))
    allocate(exts   (ilg,6))
    allocate(angstr (ilg,6))
    allocate(dmso   (ilg))
    allocate(ddmsdt (ilg))
    allocate(cszrow (ilg))
    allocate(radj   (ilg))
    allocate(dd4row (ilg))
    allocate(dox4row(ilg))
    allocate(doxdrow(ilg))
    allocate(noxdrow(ilg))
    allocate(snorow (ilg))
    allocate(hmfnrow(ilg))
    allocate(zfor   (ilg))
    allocate(depbrol(ilg))
    allocate(vbcbrd (ilg))
    allocate(voabrd (ilg))
    allocate(vasbrd (ilg))
    allocate(vssbrd (ilg))
    allocate(vmdbrd (ilg))
    allocate(vmdn   (ilg))
    allocate(vssn   (ilg))
    allocate(vinn   (ilg))
    allocate(cldt   (ilg))
    allocate(rmu    (ilg))
    !
    if (kxtra1) then
      allocate(sncnrow(ilg,ilev))
      allocate(ssunrow(ilg,ilev))
      allocate(scndrow(ilg,ilev))
      allocate(sgsprow(ilg,ilev))
      allocate(acasrow(ilg,ilev))
      allocate(acoarow(ilg,ilev))
      allocate(acbcrow(ilg,ilev))
      allocate(acno3row(ilg,ilev))
      allocate(acnh4row(ilg,ilev))
      allocate(acssrow(ilg,ilev))
      allocate(acmdrow(ilg,ilev))
      allocate(acsltrow(ilg,ilev,kints))
      allocate(acnamerow(kints))
      allocate(ntrow  (ilg,ilev))
      allocate(n20row (ilg,ilev))
      allocate(n50row (ilg,ilev))
      allocate(n100row(ilg,ilev))
      allocate(n200row(ilg,ilev))
      allocate(wtrow  (ilg,ilev))
      allocate(w20row (ilg,ilev))
      allocate(w50row (ilg,ilev))
      allocate(w100row(ilg,ilev))
      allocate(w200row(ilg,ilev))
      allocate(ccnrow (ilg,ilev))
      allocate(cc02row(ilg,ilev))
      allocate(cc04row(ilg,ilev))
      allocate(cc08row(ilg,ilev))
      allocate(cc16row(ilg,ilev))
      allocate(ccnerow(ilg,ilev))
      allocate(rcrirow(ilg,ilev))
      allocate(supsrow(ilg,ilev))
      allocate(henrrow(ilg,ilev))
      allocate(o3frrow(ilg,ilev))
      allocate(h2o2frrow(ilg,ilev))
      allocate(wparrow(ilg,ilev))
      allocate(vncnrow(ilg))
      allocate(vasnrow(ilg))
      allocate(vscdrow(ilg))
      allocate(vgsprow(ilg))
      allocate(voaerow(ilg))
      allocate(vbcerow(ilg))
      allocate(vaserow(ilg))
      allocate(vmderow(ilg))
      allocate(vsserow(ilg))
      allocate(voawrow(ilg))
      allocate(vbcwrow(ilg))
      allocate(vaswrow(ilg))
      allocate(vmdwrow(ilg))
      allocate(vsswrow(ilg))
      allocate(voadrow(ilg))
      allocate(vbcdrow(ilg))
      allocate(vasdrow(ilg))
      allocate(vmddrow(ilg))
      allocate(vssdrow(ilg))
      allocate(voagrow(ilg))
      allocate(vbcgrow(ilg))
      allocate(vasgrow(ilg))
      allocate(vmdgrow(ilg))
      allocate(vssgrow(ilg))
      allocate(vasirow(ilg))
      allocate(vas1row(ilg))
      allocate(vas2row(ilg))
      allocate(vas3row(ilg))
      allocate(vccnrow(ilg))
      allocate(vcnerow(ilg))
    !
      allocate(vbcerox(ilg))
      allocate(voaerox(ilg))
      allocate(vaserox(ilg))
      allocate(vsserox(ilg))
      allocate(vmderox(ilg))
      allocate(vbcwrox(ilg))
      allocate(voawrox(ilg))
      allocate(vaswrox(ilg))
      allocate(vsswrox(ilg))
      allocate(vmdwrox(ilg))
      allocate(vbcgrox(ilg))
      allocate(voagrox(ilg))
      allocate(vasgrox(ilg))
      allocate(vssgrox(ilg))
      allocate(vmdgrox(ilg))
      allocate(vbcdrox(ilg))
      allocate(voadrox(ilg))
      allocate(vasdrox(ilg))
      allocate(vssdrox(ilg))
      allocate(vmddrox(ilg))
      !
      allocate(acasrox(ilg,ilev))
      allocate(acoarox(ilg,ilev))
      allocate(acbcrox(ilg,ilev))
      allocate(acno3rox(ilg,ilev))
      allocate(acnh4rox(ilg,ilev))
      allocate(acssrox(ilg,ilev)) 
      allocate(acmdrox(ilg,ilev))
      allocate(acsltrox(ilg,ilev,kints))
      allocate(ntrox(ilg,ilev)) 
      allocate(n20rox(ilg,ilev))
      allocate(n50rox(ilg,ilev))
      allocate(n100rox(ilg,ilev))
      allocate(n200rox(ilg,ilev))
      allocate(wtrox(ilg,ilev))
      allocate(w20rox(ilg,ilev))
      allocate(w50rox(ilg,ilev))
      allocate(w100rox(ilg,ilev))
      allocate(w200rox(ilg,ilev))
      allocate(cc02rox(ilg,ilev))
      allocate(cc04rox(ilg,ilev))
      allocate(cc08rox(ilg,ilev))
      allocate(cc16rox(ilg,ilev))
      allocate(ssunrox(ilg,ilev))
      allocate(vasirox(ilg))
      allocate(vas1rox(ilg))
      allocate(vas2rox(ilg))
      allocate(vas3rox(ilg))
    end if
    if (kxtra2) then
      allocate(cornrow(ilg,ilev))
      allocate(cormrow(ilg,ilev))
      allocate(rsn1row(ilg,ilev))
      allocate(rsm1row(ilg,ilev))
      allocate(rsn2row(ilg,ilev))
      allocate(rsm2row(ilg,ilev))
      allocate(rsn3row(ilg,ilev))
      allocate(rsm3row(ilg,ilev))
      allocate(sdnurow(ilg,ilev,isdnum))
      allocate(sdmarow(ilg,ilev,isdnum))
      allocate(sdacrow(ilg,ilev,isdnum))
      allocate(sdcorow(ilg,ilev,isdnum))
      allocate(sssnrow(ilg,ilev,isdnum))
      allocate(smdnrow(ilg,ilev,isdnum))
      allocate(sianrow(ilg,ilev,isdnum))
      allocate(sssmrow(ilg,ilev,isdnum))
      allocate(smdmrow(ilg,ilev,isdnum))
      allocate(sewmrow(ilg,ilev,isdnum))
      allocate(ssumrow(ilg,ilev,isdnum))
      allocate(socmrow(ilg,ilev,isdnum))
      allocate(sbcmrow(ilg,ilev,isdnum))
      allocate(siwmrow(ilg,ilev,isdnum))
      allocate(sdvlrow(ilg,isdiag))
      allocate(vrn1row(ilg))
      allocate(vrm1row(ilg))
      allocate(vrn2row(ilg))
      allocate(vrm2row(ilg))
      allocate(vrn3row(ilg))
      allocate(vrm3row(ilg))
      allocate(dmskrow(ilg))
      allocate(defarow(ilg))
      allocate(defcrow(ilg))
      allocate(defzrow(ilg))
      allocate(dmacrow(ilg,isdust))
      allocate(dmcorow(ilg,isdust))
      allocate(dnacrow(ilg,isdust))
      allocate(dncorow(ilg,isdust))
      allocate(defxrow(ilg,isdiag))
      allocate(defnrow(ilg,isdiag))
      allocate(tnssrow(ilg))
      allocate(tnmdrow(ilg))
      allocate(tniarow(ilg))
      allocate(tmssrow(ilg))
      allocate(tmmdrow(ilg))
      allocate(tmocrow(ilg))
      allocate(tmbcrow(ilg))
      allocate(tmsprow(ilg))
      allocate(snssrow(ilg,isdnum))
      allocate(snmdrow(ilg,isdnum))
      allocate(sniarow(ilg,isdnum))
      allocate(smssrow(ilg,isdnum))
      allocate(smmdrow(ilg,isdnum))
      allocate(smocrow(ilg,isdnum))
      allocate(smbcrow(ilg,isdnum))
      allocate(smsprow(ilg,isdnum))
      allocate(siwhrow(ilg,isdnum))
      allocate(sewhrow(ilg,isdnum))
      allocate(pm25row(ilg,ilev))
      allocate(pm10row(ilg,ilev))
      allocate(dm25row(ilg,ilev))
      allocate(dm10row(ilg,ilev))
      !
      allocate(sdnurox(ilg,ilev,isdnum))
      allocate(sdmarox(ilg,ilev,isdnum))
      allocate(sdacrox(ilg,ilev,isdnum))
      allocate(sdcorox(ilg,ilev,isdnum))
      allocate(sssnrox(ilg,ilev,isdnum))
      allocate(smdnrox(ilg,ilev,isdnum))
      allocate(sianrox(ilg,ilev,isdnum))
      allocate(sssmrox(ilg,ilev,isdnum))
      allocate(smdmrox(ilg,ilev,isdnum))
      allocate(sewmrox(ilg,ilev,isdnum))
      allocate(ssumrox(ilg,ilev,isdnum))
      allocate(socmrox(ilg,ilev,isdnum))
      allocate(sbcmrox(ilg,ilev,isdnum))
      allocate(siwmrox(ilg,ilev,isdnum))
    end if
    !
    allocate(fcanrow(ilg,ican+1))
    allocate(smfrac (ilg))
    allocate(fcs    (ilg))
    allocate(fgs    (ilg))
    allocate(fc     (ilg))
    allocate(fg     (ilg))
    allocate(zspdso (ilg))
    allocate(zspdsbs(ilg))
    allocate(cdml   (ilg))
    allocate(cdmnl  (ilg))
    allocate(flnd   (ilg))
    allocate(focn   (ilg))
    allocate(sicn   (ilg))
    allocate(barefrac(ilg))
    allocate(bsfrac (ilg))
    allocate(pdsfrow(ilg))
    allocate(atau   (ilg))
    allocate(fcant  (ilg))
    allocate(ustarbs(ilg))
    allocate(fnrol  (ilg))
    allocate(zfsh   (ilg))
    allocate(spotrow(ilg))
    allocate(st02row(ilg))
    allocate(st03row(ilg))
    allocate(st04row(ilg))
    allocate(st06row(ilg))
    allocate(st13row(ilg))
    allocate(st14row(ilg))
    allocate(st15row(ilg))
    allocate(st16row(ilg))
    allocate(st17row(ilg))
    allocate(suz0row(ilg))
    !
    allocate(oednrow(ilg,ilev,kextt))
    allocate(oercrow(ilg,ilev,kextt))
    allocate(oidnrow(ilg,ilev))
    allocate(oircrow(ilg,ilev))
    allocate(svvbrow(ilg,ilev))
    allocate(svmbrow(ilg,ilev))
    allocate(svcbrow(ilg,ilev))
    allocate(devbrow(ilg,ilev,kextt))
    allocate(dembrow(ilg,ilev,kextt))
    allocate(decbrow(ilg,ilev,kextt))
    allocate(divbrow(ilg,ilev))
    allocate(dimbrow(ilg,ilev))
    allocate(dicbrow(ilg,ilev))
    allocate(revbrow(ilg,ilev,kextt))
    allocate(rembrow(ilg,ilev,kextt))
    allocate(recbrow(ilg,ilev,kextt))
    allocate(rivbrow(ilg,ilev))
    allocate(rimbrow(ilg,ilev))
    allocate(ricbrow(ilg,ilev))
    !
    allocate(exta   (ilg,ilev,nbs))
    allocate(exoma  (ilg,ilev,nbs))
    allocate(exomga (ilg,ilev,nbs))
    allocate(fa     (ilg,ilev,nbs))
    allocate(absa   (ilg,ilev,nbl))
    allocate(taua055(ilg,ilev,4))
    allocate(taua086(ilg,ilev,4))
    allocate(absa055(ilg,ilev,4))
    allocate(aext055(ilg,ilev))
    allocate(aext086(ilg,ilev))
    allocate(sext055(ilg,ilev))
    allocate(sext086(ilg,ilev))
    allocate(sssa055(ilg,ilev))
    allocate(dext055(ilg,ilev))
    allocate(dext086(ilg,ilev))
    allocate(dssa055(ilg,ilev))
    allocate(so4load(ilg,ilev))
    allocate(bcyload(ilg,ilev))
    allocate(bcoload(ilg,ilev))
    allocate(ocyload(ilg,ilev))
    allocate(ocoload(ilg,ilev))
    allocate(reso4  (ilg,ilev))
    allocate(rebcy  (ilg,ilev))
    allocate(reocy  (ilg,ilev))
    allocate(veso4  (ilg,ilev))
    allocate(vebcy  (ilg,ilev))
    allocate(veocy  (ilg,ilev))
    allocate(aods   (ilg,6))
    allocate(aod86  (ilg,6))
    !
    !-----------------------------------------------------------------------
    !     * initialization of various pla-related diagnostic arrays.
    !
    if (kxtra1) then
      ccnrow=0.
      ccnerow=0.
      rcrirow=0.
      supsrow=0.
      henrrow=0.
      o3frrow=0.
      h2o2frrow=0.
      wparrow=0.
      vccnrow=0.
      vcnerow=0.
    end if
    if (kxtra2) then
      sdnurow=0.
      sdmarow=0.
      sdacrow=0.
      sdcorow=0.
      sssnrow=0.
      smdnrow=0.
      sianrow=0.
      sssmrow=0.
      smdmrow=0.
      sewmrow=0.
      ssumrow=0.
      socmrow=0.
      sbcmrow=0.
      siwmrow=0.
      tnssrow=0.
      tnmdrow=0.
      tniarow=0.
      tmssrow=0.
      tmmdrow=0.
      tmocrow=0.
      tmbcrow=0.
      tmsprow=0.
      snssrow=0.
      snmdrow=0.
      sniarow=0.
      smssrow=0.
      smmdrow=0.
      smocrow=0.
      smbcrow=0.
      smsprow=0.
      siwhrow=0.
      sewhrow=0.
      pm25row=0.
      pm10row=0.
      dm25row=0.
      dm10row=0.
    end if
    !
    !     * read initial prognostic tracer fields from restart file.
    !
    call r2dfldrs('rtrac',xrow(1,1,1),ilev,ntrac)
    call r2dfldrs('strac',sfrcrol(1,1,1),ilev,ntrac)
    !
    !     * pla work fields.
    !
    call r1dfldrs('oidn',oidnrow(1,1),ilev)
    call r1dfldrs('oirc',oircrow(1,1),ilev)
    call r1dfldrs('svvb',svvbrow(1,1),ilev)
    call r1dfldrs('divb',divbrow(1,1),ilev)
    call r1dfldrs('rivb',rivbrow(1,1),ilev)
    call r2dfldrs('oedn',oednrow(1,1,1),ilev,kextt)
    call r2dfldrs('oerc',oercrow(1,1,1),ilev,kextt)
    call r2dfldrs('devb',devbrow(1,1,1),ilev,kextt)
    call r2dfldrs('revb',revbrow(1,1,1),ilev,kextt)
    call r1dfldrs('svmb',svmbrow(1,1),ilev)
    call r1dfldrs('svcb',svcbrow(1,1),ilev)
    call r1dfldrs('dimb',dimbrow(1,1),ilev)
    call r1dfldrs('dicb',dicbrow(1,1),ilev)
    call r1dfldrs('rimb',rimbrow(1,1),ilev)
    call r1dfldrs('ricb',ricbrow(1,1),ilev)
    call r2dfldrs('demb',dembrow(1,1,1),ilev,kextt)
    call r2dfldrs('decb',decbrow(1,1,1),ilev,kextt)
    call r2dfldrs('remb',rembrow(1,1,1),ilev,kextt)
    call r2dfldrs('recb',recbrow(1,1,1),ilev,kextt)
    call r2dfldrs('ghhso4',ghhso4row(1,1,1),ilev,isaintt)
    call r2dfldrs('gh2so4',gh2so4row(1,1,1),ilev,isaintt)
    call r2dfldrs('ghno3',ghno3row(1,1,1),ilev,isaintt)
    call r2dfldrs('gnh4no3',gnh4no3row(1,1,1),ilev,isaintt)
    !
    !     * pla extra diagnostic fields.
    !
    if (kxtra1) then
      call r0dfldrs('emibc',vbcerow(1))
      call r0dfldrs('emioa',voaerow(1))
      call r0dfldrs('emias',vaserow(1))
      call r0dfldrs('emiss',vsserow(1))
      call r0dfldrs('emimd',vmderow(1))
      call r0dfldrs('wetbcl',vbcwrow(1))
      call r0dfldrs('wetoal',voawrow(1))
      call r0dfldrs('wetasl',vaswrow(1))
      call r0dfldrs('wetssl',vsswrow(1))
      call r0dfldrs('wetmdl',vmdwrow(1))
      call r0dfldrs('drybc',vbcdrow(1))
      call r0dfldrs('dryoa',voadrow(1))
      call r0dfldrs('dryas',vasdrow(1))
      call r0dfldrs('dryss',vssdrow(1))
      call r0dfldrs('drymd',vmddrow(1))
      call r0dfldrs('vgtpbc',vbcgrow(1))
      call r0dfldrs('vgtpoa',voagrow(1))
      call r0dfldrs('vgtpas',vasgrow(1))
      call r0dfldrs('vgtpss',vssgrow(1))
      call r0dfldrs('vgtpmd',vmdgrow(1))
      call r0dfldrs('wetasl1',vas1row(1))
      call r0dfldrs('wetasl2',vas2row(1))
      call r0dfldrs('wetasl3',vas3row(1))
      call r0dfldrs('incldasl',vasirow(1))
      call r0dfldrs('vnuclas',vasnrow(1))
      call r0dfldrs('vnucln',vncnrow(1))
      call r0dfldrs('vcondas',vscdrow(1))
      call r0dfldrs('vgppsa',vgsprow(1))
      call r0dfldrs('emimdacc',defarow(1))
      call r0dfldrs('emimdcoa',defcrow(1))
      call r0dfldrs('emimdcoz',defzrow(1))
      call r1dfldrs('nuclas',ssunrow(1,1),ilev)
      call r1dfldrs('nucln',sncnrow(1,1),ilev)
      call r1dfldrs('condas',scndrow(1,1),ilev)
      call r1dfldrs('gppsa',sgsprow(1,1),ilev)
      call r1dfldrs('concasulfcomp',acasrow(1,1),ilev)
      call r1dfldrs('concaorgcomp',acoarow(1,1),ilev)
      call r1dfldrs('concablkcarb',acbcrow(1,1),ilev)
      call r1dfldrs('concanitrate',acno3row(1,1),ilev)
      call r1dfldrs('concaammonium',acnh4row(1,1),ilev)
      call r1dfldrs('concaseasalt',acssrow(1,1),ilev)
      call r1dfldrs('concamindust',acmdrow(1,1),ilev)
      do i=1,kints
        k = pislti(i)
        acnamerow(i)=sltname(k)
        call r1dfldrs(trim(acnamerow(i)),acsltrow(1,1,i),ilev)
      end do
      call r1dfldrs('ratio_nh4_s_1',xfrcrow(1,1,1),ilev)
      call r1dfldrs('ratio_nh4_s_2',xfrcrow(1,1,2),ilev)
      call r1dfldrs('ratio_nh4_s_3',xfrcrow(1,1,3),ilev)
      call r1dfldrs('cn0',ntrow(1,1),ilev)
      call r1dfldrs('cn20',n20row(1,1),ilev)
      call r1dfldrs('cn50',n50row(1,1),ilev)
      call r1dfldrs('cn100',n100row(1,1),ilev)
      call r1dfldrs('cn200',n200row(1,1),ilev)
      call r1dfldrs('wcn0',wtrow(1,1),ilev)
      call r1dfldrs('wcn20',w20row(1,1),ilev)
      call r1dfldrs('wcn50',w50row(1,1),ilev)
      call r1dfldrs('wcn100',w100row(1,1),ilev)
      call r1dfldrs('wcn200',w200row(1,1),ilev)
      call r1dfldrs('ccnc02',cc02row(1,1),ilev)
      call r1dfldrs('ccnc04',cc04row(1,1),ilev)
      call r1dfldrs('ccnc08',cc08row(1,1),ilev)
      call r1dfldrs('ccnc16',cc16row(1,1),ilev)
    end if
    if (kxtra2) then
      call r0dfldrs('vresn1',vrn1row(1))
      call r0dfldrs('vresn2',vrn2row(1))
      call r0dfldrs('vresn3',vrn3row(1))
      call r0dfldrs('vresm1',vrm1row(1))
      call r0dfldrs('vresm2',vrm2row(1))
      call r0dfldrs('vresm3',vrm3row(1))
      call r1dfldrs('resn',cornrow(1,1),ilev)
      call r1dfldrs('resm',cormrow(1,1),ilev)
      call r1dfldrs('resn1',rsn1row(1,1),ilev)
      call r1dfldrs('resn2',rsn2row(1,1),ilev)
      call r1dfldrs('resn3',rsn3row(1,1),ilev)
      call r1dfldrs('resm1',rsm1row(1,1),ilev)
      call r1dfldrs('resm2',rsm2row(1,1),ilev)
      call r1dfldrs('resm3',rsm3row(1,1),ilev)
      call r1dfldrs('vsdvl',sdvlrow(1,1),isdiag)
      call r1dfldrs('defxmd',defxrow(1,1),isdiag)
      call r1dfldrs('defnmd',defnrow(1,1),isdiag)
      call r1dfldrs('diagmd1',dmacrow(1,1),isdust)
      call r1dfldrs('diagmd2',dmcorow(1,1),isdust)
      call r1dfldrs('diagmdn1',dnacrow(1,1),isdust)
      call r1dfldrs('diagmdn2',dncorow(1,1),isdust)
    end if
    if (lsvdust) then
      call r0dfldrs('dumask',dmskrow(1))
    end if
    !
    !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    !
    !-----------------------------------------------------------------------
    !     * prognostic growth calculations and diagnosis of properties of
    !     * the size distribution. loop over all time steps as specified
    !     * in model boundary conditions.
    !
    write(6,'(A19)') 'TIME INTEGRATION...'
    write(6,'(1X)')
    ichk=0
    do nd=1,ndim
      if (dim(nd)%name(1:5)=='time ' ) then
        ichk=ichk+1
        ndtim=nd
      end if
    end do
    if (ichk /= 1) call xit('MAIN',-18)
    ity=0
    do it=1,nstp
      !
      !----------------------------------------------------------------------
      !       time information.
      !----------------------------------------------------------------------
      !
      itx=it+inits
      nday=int(nint(dim(ndtim)%val(itx))/yspday)
      nhr=int((nint(dim(ndtim)%val(itx))-nday*yspday)/ysphr)
      nmin=int((nint(dim(ndtim)%val(itx))-nday*yspday-nhr*ysphr) &
                 /yspmin)
      nsec=nint(dim(ndtim)%val(itx))-nday*yspday-nhr*ysphr &
                 -nmin*yspmin
      write(6,'(A,I4,A,I3,A2,I0.2,A1,I0.2,A1,I0.2,A1)') '================== Step:',it, &
        ' Time(DHMS):',nday+1,' (',nhr,':',nmin,':',nsec,') =================='
      !         WRITE(6,'(A21,I3,A2,I2,A1,I2,A1,I2,A1)') &
      !           'DAY (HOUR:MIN:SEC) = ',NDAY+1,' (',NHR,':',NMIN,':',NSEC,')'
      !
      !----------------------------------------------------------------------
      !       load current boundary conditions for pam and other routines.
      !----------------------------------------------------------------------
      !
      call r2dfld('paf',flv1t,ilev1,nstp,1,ilev1,it,it)  ! Air pressure at grid cell interfaces (Pa)
      pft(:)=flv1t(1,it)
      do iz=1,ilev
        pf(1,iz)=flv1t(iz+1,it)
      end do
      pressg(1)=flv1t(ilev1,it)                           ! surface pressure (pa)
      call r2dfld('pa',flvt,ilev,nstp,1,ilev,it,it)       ! Air pressure (Pa)
      ph(1,:)=flvt(:,it)
      call r2dfld('taf',flv1t,ilev1,nstp,1,ilev1,it,it)   ! Air temperature at grid cell interfaces (K)
      do iz=1,ilev
        tfrow(1,iz)=flv1t(iz+1,it)
      end do
      call r2dfld('ta',flvt,ilev,nstp,1,ilev,it,it)       ! Air temperature (K)
      throwr(1,:)=flvt(:,it)
      call r2dfld('ua',flvt,ilev,nstp,1,ilev,it,it)       ! Horizontal wind speed (m/s)
      urowr(1,:)=flvt(:,it)
      call r2dfld('wa',flvt,ilev,nstp,1,ilev,it,it)       ! Vertical wind speed (m/s)
      wg(1,:)=flvt(:,it)
      call r2dfld('rv',flvt,ilev,nstp,1,ilev,it,it)       ! Water vapour mass mixing ratio (kg/kg)
      qrowr(1,:)=flvt(:,it)
      call r2dfld('rl',flvt,ilev,nstp,1,ilev,it,it)       ! Liquid water mass mixing ratio (kg/kg)
      qlwcr(1,:)=flvt(:,it)
      call r2dfld('perta',flvt,ilev,nstp,1,ilev,it,it)    ! Temperature perturbation (K/s)
      perta(1,:)=flvt(:,it)
      call r2dfld('perrv',flvt,ilev,nstp,1,ilev,it,it)    ! Water mixing ratio perturbation (kg/kg/s)
      perrv(1,:)=flvt(:,it)
      call r1dflds('rliqgnd',fts,it)                ! Soil water content (kg/kg)
      thliqg(1)=fts
      call r1dflds('zo',fts,it)                     ! Roughness length (m)
      zo(1)=fts
      call r1dflds('tsurf',fts,it)                  ! Surface temperature of ground (K)
      gtrow(1)=fts
      !
      !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
      !
      call r3dfld('rtrac',flvtn,ilev,nstp,ntrac,1,ilev,it,it,1,ntrac)
      do n=1,ntrac
        xrowr(1,:,n)=flvtn(:,it,n)
      end do
      call r3dfld('strac',flvtn,ilev,nstp,ntrac,1,ilev,it,it,1,ntrac)
      do n=1,ntrac
        sfrcr(1,:,n)=flvtn(:,it,n)
      end do
      call r2dfld('rvo3',flvt,ilev,nstp,1,ilev,it,it)
      o3row(1,:)=flvt(:,it)
      call r2dfld('rvoh',flvt,ilev,nstp,1,ilev,it,it)
      ohrow(1,:)=flvt(:,it)
      call r2dfld('rvno3',flvt,ilev,nstp,1,ilev,it,it)
      no3row(1,:)=flvt(:,it)
      call r2dfld('rvhno3',flvt,ilev,nstp,1,ilev,it,it)
      hno3row(1,:)=flvt(:,it)
      call r2dfld('rvnh3',flvt,ilev,nstp,1,ilev,it,it)
      nh3row(1,:)=flvt(:,it)
      call r2dfld('rvnh4',flvt,ilev,nstp,1,ilev,it,it)
      nh4row(1,:)=flvt(:,it)
      call r2dfld('rvh2o2',flvt,ilev,nstp,1,ilev,it,it)
      bghpo(1,:)=flvt(:,it)
      call r2dfld('emiso2',flvt,ilev,nstp,1,ilev,it,it)
      so2em(1,:)=flvt(:,it)
      call r2dfld('emisoap',flvt,ilev,nstp,1,ilev,it,it)
      orgem(1,:)=flvt(:,it)
      call r2dfld('eminh3',flvt,ilev,nstp,1,ilev,it,it)
      nh3em(1,:)=flvt(:,it)
      call r2dfld('emihno3',flvt,ilev,nstp,1,ilev,it,it)
      hno3em(1,:)=flvt(:,it)
      call r2dfld('emibc1',flvt,ilev,nstp,1,ilev,it,it)
      dbcem1(1,:)=flvt(:,it)
      call r2dfld('emibc2',flvt,ilev,nstp,1,ilev,it,it)
      dbcem2(1,:)=flvt(:,it)
      call r2dfld('emibc3',flvt,ilev,nstp,1,ilev,it,it)
      dbcem3(1,:)=flvt(:,it)
      call r2dfld('emibc4',flvt,ilev,nstp,1,ilev,it,it)
      dbcem4(1,:)=flvt(:,it)
      call r2dfld('emioa1',flvt,ilev,nstp,1,ilev,it,it)
      docem1(1,:)=flvt(:,it)
      call r2dfld('emioa2',flvt,ilev,nstp,1,ilev,it,it)
      docem2(1,:)=flvt(:,it)
      call r2dfld('emioa3',flvt,ilev,nstp,1,ilev,it,it)
      docem3(1,:)=flvt(:,it)
      call r2dfld('emioa4',flvt,ilev,nstp,1,ilev,it,it)
      docem4(1,:)=flvt(:,it)
      call r2dfld('emias1',flvt,ilev,nstp,1,ilev,it,it)
      dsuem1(1,:)=flvt(:,it)
      call r2dfld('emias2',flvt,ilev,nstp,1,ilev,it,it)
      dsuem2(1,:)=flvt(:,it)
      call r2dfld('emias3',flvt,ilev,nstp,1,ilev,it,it)
      dsuem3(1,:)=flvt(:,it)
      call r2dfld('emias4',flvt,ilev,nstp,1,ilev,it,it)
      dsuem4(1,:)=flvt(:,it)
      call r1dflds('dmso',fts,it)
      dmso(1)=fts
      call r1dflds('flnd',fts,it)
      flnd(1)=fts
      call r1dflds('focn',fts,it)
      focn(1)=fts
      call r1dflds('sicn',fts,it)
      sicn(1)=fts
      call r1dflds('fsm',fts,it)
      smfrac(1)=fts
      call r1dflds('fcan1',fts,it)
      fcanrow(1,1)=fts
      call r1dflds('fcan2',fts,it)
      fcanrow(1,2)=fts
      call r1dflds('fcan3',fts,it)
      fcanrow(1,3)=fts
      call r1dflds('fcan4',fts,it)
      fcanrow(1,4)=fts
      call r1dflds('fsnw',fts,it)
      fnrol(1)=fts
      call r1dflds('suzo',fts,it)
      suz0row(1)=fts
      call r1dflds('spot',fts,it)
      spotrow(1)=fts
      call r1dflds('st2',fts,it)
      st02row(1)=fts
      call r1dflds('st3',fts,it)
      st03row(1)=fts
      call r1dflds('st4',fts,it)
      st04row(1)=fts
      call r1dflds('st6',fts,it)
      st06row(1)=fts
      call r1dflds('st13',fts,it)
      st13row(1)=fts
      call r1dflds('st14',fts,it)
      st14row(1)=fts
      call r1dflds('st15',fts,it)
      st15row(1)=fts
      call r1dflds('st16',fts,it)
      st16row(1)=fts
      call r1dflds('st17',fts,it)
      st17row(1)=fts
      call r1dflds('fbgnd',fts,it)
      bsfrac(1)=fts
      call r1dflds('fpds',fts,it)
      pdsfrow(1)=fts
      !
      !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
      !
      vrow=0.
      !
      !----------------------------------------------------------------------
      !       pressure-level information.
      !----------------------------------------------------------------------
      !
      shtj(:,1)=pft(:)/pressg(:)
      dp(:,1)=pf(:,1)-pft(:)
      do iz=2,ilev
        shtj(:,iz)=pf(:,iz-1)/pressg(:)
        dp(:,iz)=pf(:,iz)-pf(:,iz-1)
      end do
      do iz=1,ilev
        shj(:,iz)=ph(:,iz)/pressg(:)
        dshj(:,iz)=dp(:,iz)/pressg(:)
        dpog(:,iz)=pressg(:) * dshj(:,iz) / grav
      end do
      !
      !----------------------------------------------------------------------
      !       insert temperature and moisture perturbations (if applicable).
      !----------------------------------------------------------------------
      !
      throw=throw+dt*perta
      qrow=qrow+dt*perrv
      taux=tauxr
      taut=tautr
      tauq=tauqr
      taum=taumr
      if (it < modl%trax) taux=0.
      if (it < modl%trat) taut=0.
      if (it < modl%traq) tauq=0.
      !
      !----------------------------------------------------------------------
      !       vertical advection (subsidence). the code contains the option
      !       to advect tracers (xrow), which is currently unused.
      !----------------------------------------------------------------------
      !
      call vadv(dxdt,xrow,dtdt,throw,dqdt,qrow,dqldt,qlwc, &
                  dudt,urow,wg,zf,zh,ph,dp,almc,almx, &
                  dt,il1,il2,ilg,ilev,ntrac)
      xrow=max(xrow+dxdt*dt,0.)
      throw=throw+dtdt*dt
      qrow = qrow+dqdt*dt
      qlwc = qlwc+dqldt*dt
      urow = urow+dudt*dt
      !
      dtadv=dtdt*real(yspday)
      dqadv=dqdt*real(yspday)
      !
      !       * specified updraft wind speed and/or cloud droplet number
      !
      if (it >= modl%trup .and. abs(modl%cdnn + spv) > 0.001) &
          modl%cdn=modl%cdnn
      if (abs(modl%cdn + spv) > 0.001) zcdnrow=modl%cdn*1.e+06
      cdnrow=1.e-06*zcdnrow
      !
      !----------------------------------------------------------------------
      !       vertical diffusion. the code contains the option
      !       to mix tracers (xrow), which is currently unused.
      !----------------------------------------------------------------------
      isub=30
      dts=dt/real(isub)
      dtvdf=0.
      dqvdf=0.
      do is=1,isub
        call vrtdf(dxdt,xrow,dtdt,throw,dqdt,qrow,dqldt,qlwc, &
                     dudt,urow,vrow,wsub,rkh,rkm,ri,cdm,ustar,zspd, &
                     zspda,zf,pf,tfrow,zh,ph,dp,almc,almx,pbltrow,tvp, &
                     qsens,qlat,zclf,gtrow,thliqg,zo,shtj,shj,dshj, &
                     pressg,dts,modl%nugalt,il1,il2,ilg,ilev,ntrac)
        xrow=max(xrow+dxdt*dts,0.)
        throw=throw+dtdt*dts
        qrow = qrow+dqdt*dts
        qlwc = qlwc+dqldt*dts
        urow = urow+dudt*dts
        dtvdf=dtvdf+dtdt*real(yspday)/real(isub)
        dqvdf=dqvdf+(dqdt+dqldt)*real(yspday)/real(isub)
      end do
      !
      !----------------------------------------------------------------------
      !       simple microphysics for warm clouds.
      !----------------------------------------------------------------------
      !
      dtdt=throw
      dqdt=qrow+qlwc
      call cldphys(zclf,pcp,clrfr,clrfs,zfrain,zfsnow,zfevap, &
                     zfsubl,zmlwc,zmratep,rh,rhc,hmn,qtn,qrow,qlwc, &
                     zcdnrow,qcwa,throw,ph,zh,dp,almc,almx,dt,ilg,ilev, &
                     modl%case)
      dtdt=(throw-dtdt)/dt
      dqdt=(qrow+qlwc-dqdt)/dt
      !
      dtphs=dtdt*real(yspday)
      dqphs=dqdt*real(yspday)
      !
      !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
      !
      !----------------------------------------------------------------------
      !       land-use type fractions (from class).
      !----------------------------------------------------------------------
      !
      fcant=sum(fcanrow,dim=2)
      fcs=fnrol*fcant          ! fraction for canopy over snow.
      fgs=fnrol*(1.-fcant)     ! fraction for snow-covered ground.
      fc=(1.-fnrol)*fcant      ! fraction for canopy over bare ground.
      fg=(1.-fnrol)*(1.-fcant) ! fraction for bare ground.
      fcanrow(:,5)=0.
      !
      !       * specify vertical velocity for aerosol activation.
      !
      !        wsub=.03
      !
      !       * drag coefficients above ground (normalized, dimensionless) above
      !       * ocean and land, and friction velocity for bare ground (m/sec).
      !
      cdmnl=cdm
      cdml=cdm
      ustarbs=ustar
      !
      !       * wind speeds at anemometer level above ocean and bare ground (m/sec).
      !
      zspdso=zspda
      zspdsbs=zspda
      !
      !       * total cloud fraction and solar zenith angle (for diagnostics).
      !
      cldt=0.
      do l=1,ilev
        cldt=max(cldt,zclf(:,l))
      end do
      rmu=1.
      !
      !----------------------------------------------------------------------
      !       emissions of gas-phase species.
      !----------------------------------------------------------------------
      !
      !       * insert direct emissions in each layer.
      !
      !       note on units of tracers: all tracer mass mixing ratios
      !       are for total (dry) masses of tracers, except so2, dms, and h2o2.
      !       the latter tracers are for mass of sulphur so that chemical
      !       conversions between these tracers are straightforward.
      !
      dxdt=0.
      wso2=64.059e-03
      dxdt(:,:,iso2)=so2em(:,:)*ws/wso2  ! so2 emissions (kg-s/m2/sec)
      dxdt(:,:,igsp)=orgem(:,:)
      if ( knitrate ) then
        dxdt(:,:,inh3)=nh3em(:,:)
        dxdt(:,:,ihno3)=hno3em(:,:)
      endif
      xrow=max(xrow+dxdt*dt,0.)
      !
      !       * dms emissions (kg-s/m2/sec).
      !
      call emidms(ddmsdt,focn,dmso,gtrow,zspdso,dp,ilg,ilev)
      xrow(:,ilev,idms)=xrow(:,ilev,idms) &
                           +ddmsdt*dt*grav/dp(:,ilev)
      !
      !----------------------------------------------------------------------
      !       gas-phase chemistry and dry deposition of so2.
      !----------------------------------------------------------------------
      !
      !     * calculate cosine of current local zenith angle (cszrow).
      !
      doy  = modl%sdoy + nday                               ! current day of year
      dec  = 23.45*sin((2.0*(283.0+doy)/365.0)*pi)/180.0*pi ! declination of earth for current doy (radians)
      radj = modl%lat*pi/180.                               ! latitude (radians)
      frtime=(float(nhr)*3600.+(float(nmin)*60.)+(float(nsec))) ! fractional time of day
      hr_angle=(2.*pi*(frtime/86400.+0./360.))  ! hour angle (radians)
      !
      do il=il1,il2
        cszrow(il) = sin(radj(il))*sin(dec) - cos(radj(il))*cos(dec)*cos(hr_angle)
        cszrow(il) = max(cszrow(il),zero)
      end do
      !
      !     * calculate fraction of sunlit hours per day (zdayl).
      !
      call sunlit_hours_per_day(radj,sin(dec),cos(dec),il1,il2,ilg,zdayl)
      !
      !     * gas-phase chemistry
      !
      call xtchempam(xrow,throw,qrow, &
                       sgpp,dshj,shj,cszrow,zdayl,pressg,iaind,ntracp, &
                       sfrcrol,ohrow,bghpo,o3row,no3row, &
                       dox4row,doxdrow,noxdrow,zclf,zmratep,zfsnow, &
                       zfrain,zmlwc,zfevap,clrfr,clrfs,zfsubl,atau, &
                       itrwet,iso2,idms,ihpo,dt, &
                       ntrac,ilg,il1,il2,ilev)
      ogpp=0.
      snorow=0.
      hmfnrow=0.
      zfor=0.
      call drydepg(xrow,flnd,gtrow,gtrow,pressg,dshj,throw, &
                     shj,sicn,snorow,thliqg,qrow,hmfnrow, &
                     zfor,dd4row,dt,iso2,ilg,il1,il2,ilev,ntrac)
      !
      ! Estimate surface dust emission flux
      !
      ! bsfrac is the bare soil fraction passed from cccma gcm land scheme class (default).
      ! bsfrac is combined with the soil moisture criterion (w0) to obtain the potential dust
      ! source area.
      ! pdsfrow is a prescribed potential dust source areal :: fraction obtained from an offline
      ! terrestrial model, in which the soil moisture & snow cover criteria were satisfied.
      ! pdsfrow is only applied for the purpose of dust parameterization development.
      !
      if (cccmabf) then
        barefrac = bsfrac(il1:il2)
      else
        barefrac = pdsfrow(il1:il2)
      end if
      ! --------------------------------------------------------------
      !  Calculate emission flux per gridcell in 192 size bins.
      !  Results are in cgs account for barefrac but not flnd.
      !
      call dustflux(fluxmas, dmskrow,                                     &
                ustarbs, zspdsbs, flndrow, barefrac, gtrow, smfrac, fnrol, &
                suz0row, spotrow, st01row, st02row, st03row, st04row,    &
                st06row, st13row, st14row, st15row, st16row, st17row,    &
                il1, il2, ilg)
      !
      ! Open water (ocean) fraction, for sea-salt emission calculations
      do il=1,ilga
         if (focn > 0.0 .and. sicn(il) <= sicn_crt) then
            focn(il) = focn(il) * (1. - sicn(il))
         else
            focn(il) = 0.0
         end if
      end do
      !----------------------------------------------------------------------
      !       interface with pla aerosol model (pam).
      !----------------------------------------------------------------------
      !
      leva=ilev-1
      ilga = il2 - il1 + 1
      call pamdriv(oednrow,oercrow,oidnrow,oircrow, &
                     svvbrow,svmbrow,svcbrow, &
                     devbrow,dembrow,decbrow,divbrow,dimbrow,dicbrow, &
                     revbrow,rembrow,recbrow,rivbrow,rimbrow,ricbrow, &
                     xrow,sfrcrol,iaindt,ilg,ntrac, &
                     il1,il2,iso2,ihpo,igs6,igsp,ihno3,inh3,ntracp, &
                     ilev,ilev,ican,zh,zf,ph,pf,dp,throw,qrow, &
                     qtn,hmn,rhc,rh,wg,wsub,zmratep,zmlwc,zfsnow, &
                     zfrain,zclf,clrfr,clrfs,zfevap,zfsubl, &
                     pbltrow,fcs,fgs,fc,fg,zspd,zspdso,cdml,cdmnl, &
                     flnd,focn,fcanrow,atau,zfsh,pressg, &
                     sgpp,ogpp,docem1,docem2,docem3,docem4,dbcem1, &
                     dbcem2,dbcem3,dbcem4,dsuem1,dsuem2,dsuem3, &
                     dsuem4,o3row,hno3row,nh3row,nh4row,dt, &
                     ghhso4row,gh2so4row,ghno3row,gnh4no3row, &
                     co2_ppm,itx,tmin,zcdnpam,bcicrow,depbrol,fluxmas, &
                     cornrow,cormrow,rsn1row,rsm1row, &
                     vrn1row,vrm1row,rsn2row,rsm2row,vrn2row, &
                     vrm2row,rsn3row,rsm3row,vrn3row,vrm3row, &
                     vncnrow,vasnrow,vscdrow,vgsprow,sncnrow, &
                     ssunrox,scndrow,sgsprow,defxrow,defnrow, &
                     acasrox,acoarox,acbcrox,acno3rox,acnh4rox, &
                     acssrox,acmdrox,acsltrox, &
                     ntrox,n20rox,n50rox,n100rox,n200rox, &
                     wtrox,w20rox,w50rox,w100rox,w200rox,ccnrow, &
                     ccnerow,cc02rox,cc04rox,cc08rox,cc16rox, &
                     rcrirow,supsrow,voaerox,vbcerox,vaserox, &
                     vmderox,vsserox,voawrox,vbcwrox,vaswrox, &
                     vmdwrox,vsswrox,voadrox,vbcdrox,vasdrox, &
                     vmddrox,vssdrox,voagrox,vbcgrox,vasgrox, &
                     vmdgrox,vssgrox,vasirox,vas1rox,vas2rox, &
                     vas3rox,henrrow,o3frrow,h2o2frrow,wparrow, &
                     vccnrow,vcnerow,dmacrow,dmcorow,dnacrow, &
                     dncorow,defarow,defcrow,defzrow, &
                     lsvdust,knitrate,leva, ilga, mynode, &
                     pevdrm, pevdrn, pivdrm, pivdrn)
      !
      !       * diagnostic calculations for aerosol optical and other
      !       * properties.
      !
      leva = ilev
      call pamdiag(xrow,ilg,ntrac,iaindt,il1,il2,ilev,ilev, leva,ilga, &
                     dp,throw,rhc,ph,cldt,rmu, &
                     ssldrow,ressrow,vessrow,dsldrow,redsrow, &
                     vedsrow,bcldrow,rebcrow,vebcrow,ocldrow, &
                     reocrow,veocrow,amldrow,reamrow,veamrow, &
                     fr1row,fr2row,sulifrc,rsuifrc,vsuifrc, &
                     f1sufrc,f2sufrc,bclifrc,rbcifrc,vbcifrc, &
                     f1bcfrc,f2bcfrc,oclifrc,rocifrc,vocifrc, &
                     f1ocfrc,f2ocfrc,sdvlrow,sdnurox,sdmarox, &
                     sdacrox,sdcorox,sssnrox,smdnrox,sianrox, &
                     sssmrox,smdmrox,sewmrox,ssumrox,socmrox, &
                     sbcmrox,siwmrox,tnssrow,tnmdrow,tniarow, &
                     tmssrow,tmmdrow,tmocrow,tmbcrow,tmsprow, &
                     snssrow,snmdrow,sniarow,smssrow,smmdrow, &
                     smocrow,smbcrow,smsprow,siwhrow,sewhrow, &
                     pm25row,pm10row,dm25row,dm10row,xfrcrow, &
                     dt, rtstep, radfrc)
      !
      !       * use simulated cloud droplet number from pam for cloud microphysics.
      !
      if (kcdnc) zcdnrow=zcdnpam
      !
      !----------------------------------------------------------------------
      !       * aerosol radiative properties.
      !----------------------------------------------------------------------
      !
      exta   = 1.0e-20
      exoma  = 1.0e-20
      exomga = 1.0e-20
      fa     = 0.0
      absa   = 1.0e-20
      dprad  = dp*0.1/grav ! units for dprad are g/cm2 = 0.1 kg/m2
      aods   = 0.
      aod86  = 0.
      mass   = 0.
      abss   = 0.
      exts   = 0.
      angstr = 0.
      !
      !     * mass mixing ratios of internally mixed aerosol species.
      !
      do k = 1, ilev
        do i = il1, il2
          fr3          = min(max((1. - fr1row(i,k) - fr2row(i,k)), &
                         0.),1.)
          so4load(i,k) = fr1row(i,k) * amldrow(i,k)
          bcyload(i,k) = fr2row(i,k) * amldrow(i,k)
          ocyload(i,k) = fr3 * amldrow(i,k)
          !
          !     * mass mixing ratios of externally mixed aerosol species.
          !
          bcoload(i,k) = bcldrow(i,k)
          ocoload(i,k) = ocldrow(i,k)
          !
          !     * effective radius and variance of hydrophilic species that
          !     * are treated as externally mixed (unused).
          !
          reso4(i,k) = reamrow(i,k)
          rebcy(i,k) = reamrow(i,k)
          reocy(i,k) = reamrow(i,k)
          veso4(i,k) = veamrow(i,k)
          vebcy(i,k) = veamrow(i,k)
          veocy(i,k) = veamrow(i,k)
        end do
      end do
      !
      !----------------------------------------------------------------------
      !       * calculate the aerosol optical properties for internal mixing of
      !       * sulfate, bc and oc. aerosol is hygroscopic growth dependent,
      !       * continuous size distribution.
      !
      call aeromx3op1 (exta, exoma, exomga, fa, absa, taua055, absa055, &
                       taua086, rhc, so4load, bcoload, bcyload,ocoload, &
                       ocyload, reamrow, veamrow, reso4, veso4, rebcy,  &
                       vebcy, reocy, veocy, rebcrow, vebcrow,           &
                       il1, il2, ilg, ilev)
      do k = 1, ilev
        do i = il1, il2
          fr3          = min(max((1. - fr1row(i,k) - fr2row(i,k)), &
                         0.),1.)
          am3loads      =  10000. * amldrow(i,k) * dprad(i,k)
          !
          aods(i,1)     =  aods(i,1) +  taua055(i,k,1) * dprad(i,k)
          aods(i,4)     =  aods(i,4) +  taua055(i,k,2) * dprad(i,k)
          aods(i,5)     =  aods(i,5) +  taua055(i,k,3) * dprad(i,k)
          aods(i,6)     =  aods(i,6) +  taua055(i,k,4) * dprad(i,k)
          aod86(i,1)    =  aod86(i,1) + taua086(i,k,1) * dprad(i,k)
          aod86(i,4)    =  aod86(i,4) + taua086(i,k,2) * dprad(i,k)
          aod86(i,5)    =  aod86(i,5) + taua086(i,k,3) * dprad(i,k)
          aod86(i,6)    =  aod86(i,6) + taua086(i,k,4) * dprad(i,k)
          !
          mass(i,1)     =  mass(i,1) + am3loads * fr1row(i,k)
          mass(i,4)     =  mass(i,4) + am3loads * fr2row(i,k)
          mass(i,5)     =  mass(i,5) + am3loads * fr3
          mass(i,6)     =  mass(i,6) + am3loads
          !
          abss(i,1)     =  abss(i,1) + absa055(i,k,1) * dprad(i,k)
          abss(i,4)     =  abss(i,4) + absa055(i,k,2) * dprad(i,k)
          abss(i,5)     =  abss(i,5) + absa055(i,k,3) * dprad(i,k)
          abss(i,6)     =  abss(i,6) + absa055(i,k,4) * dprad(i,k)
        end do
      end do
      !
      !----------------------------------------------------------------------
      !       * calculate the sea salt (ss) aerosol optical properties, the
      !       * aerosol is hygroscopic growth dependent, continuous size
      !       * distribution.
      !
      call ssaltaerop1(exta, exoma, exomga, fa, absa, sext055, sext086, &
                       sssa055, rhc, ssldrow, ressrow, vessrow,         &
                       il1, il2, ilg, ilev)
      !
      do k = 1, ilev
        do i = il1, il2
          ssloads       =  10000.0 * ssldrow(i,k) * dprad(i,k)
          x55           =  sext055(i,k) * ssloads
          x86           =  sext086(i,k) * ssloads
          !
          aod86(i,2)    =  aod86(i,2) + x86
          aods(i,2)     =  aods(i,2) + x55
          mass(i,2)     =  mass(i,2) + ssloads
          abss(i,2)     =  abss(i,2) + x55 * (1.0 - sssa055(i,k))
        end do
      end do
      !
      !----------------------------------------------------------------------
      !       * calculate the dust (ds) aerosol optical properties, no
      !       * hygroscopic effect, continuous size distribution.
      !
      call dustaerop1(exta, exoma, exomga, fa, absa, dext055, dext086, dssa055, &
                      dsldrow, redsrow, vedsrow, il1, il2,ilg, ilev)
      !
      do k = 1, ilev
        do i = il1, il2
          dsloads       =  10000.0 * dsldrow(i,k) * dprad(i,k)
          x55           =  dext055(i,k) * dsloads
          x86           =  dext086(i,k) * dsloads
          !
          aod86(i,3)    =  aod86(i,3) + x86
          aods(i,3)     =  aods(i,3) + x55
          mass(i,3)     =  mass(i,3) + dsloads
          abss(i,3)     =  abss(i,3) + x55 * (1.0 - dssa055(i,k))
        end do
      end do
      !
      !----------------------------------------------------------------------
      !       * diagnose all aerosol radiative properties.
      !
      do i = il1, il2
        aods(i,6)     =  aods(i,6) + aods(i,2) + aods(i,3)
        abss(i,6)     =  abss(i,6) + abss(i,2) + abss(i,3)
        mass(i,6)     =  mass(i,6) + mass(i,2) + mass(i,3)
        aod86(i,6)    =  aod86(i,6) + aod86(i,2) + aod86(i,3)
        do j = 1, 6
          if (mass(i,j) > 0.0) then
            exts(i,j) =  aods(i,j) / mass(i,j)
          else
            exts(i,j) =  0.0
          end if
        end do
        do j = 1, 6
          if (aod86(i,j) < 1.e-05) then
            angstr(i,j)   =  0.0
          else
            angstr(i,j)   =  2.20843 * log (aods(i,j) / aod86(i,j))
          end if
        end do
      end do
      !
      !----------------------------------------------------------------------
      !       diagnose tracer burdens and concentrations.
      !----------------------------------------------------------------------
      !
      rhoa=ph/(rgas*throw)
      xburd=0.
      do n=1,ntrac
        do iz=1,ilev
          xburd(:,n)=xburd(:,n)+xrow(:,iz,n)*dp(:,iz)/grav
        end do
      end do
      call trburd (voabrd,vbcbrd,vasbrd,vmdbrd,vssbrd,xrow, &
                     dpog,ntrac,iaindt,il1,il2,ilg,ilev,msgt)
      call trconc (coacnc,cbccnc,cascnc,cno3cnc,cnh4cnc,cmdcnc,csscnc,xrow,rhoa, &
                     ntrac,iaindt,il1,il2,ilg,ilev,msgt)
      call trnum (cssn,cmdn,cinn,vssn,vmdn,vinn,xrow,rhoa, &
                    dpog,ntrac,iaindt,il1,il2,ilg,ilev,msgt)
      if ( knitrate ) then
        chno3cnc=xrow(:,:,ihno3)*rhoa
        cnh3cnc=xrow(:,:,inh3)*rhoa
      else
        chno3cnc=yna
        cnh3cnc=yna
      endif
      csoapcnc=xrow(:,:,igsp)*rhoa
      ch2so4cnc=xrow(:,:,igs6)*rhoa
      !
      !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
      !
      !----------------------------------------------------------------------
      !       nudge tracers, temperature, and moisture profiles towards
      !       specified large-scale values.
      !----------------------------------------------------------------------
      !
      !! !
      !        where ( tauq < taul - 1.e-20)
      !          qrowr=qrowr*0.9
      !       end where
      where (taux < taul - 1.e-20)
        dxdt=-(xrow-xrowr)/max(taux,dt)
      else where
        dxdt=0.
      end where
      where (taut < taul - 1.e-20)
        dtdt=-(throw-throwr)/max(taut,dt)
      else where
        dtdt=0.
      end where
      where (tauq < taul - 1.e-20)
        dqdt=-(qrow-qrowr)/max(tauq,dt)
      else where
        dqdt=0.
      end where
      where (tauq < taul - 1.e-20)
        dqldt=-(qlwc-qlwcr)/max(tauq,dt)
      else where
        dqldt=0.
      end where
      where (taum < taul - 1.e-20)
        dudt=-(urow-urowr)/max(taum,dt)
      else where
        dudt=0.
      end where
      !
      xrow=max(xrow+dxdt*dt,0.)
      throw=throw+dt*dtdt
      qrow=qrow+dt*dqdt
      qlwc=qlwc+dt*dqldt
      urow=urow+dt*dudt
      !
      where (taux < 1.e-03)
        dxdt=dxdt+(xrowr-xrow)/dt
        xrow=xrowr
      end where
      where (taut < 1.e-03)
        dtdt=dtdt+(throwr-throw)/dt
        throw=throwr
      end where
      where (tauq < 1.e-03)
        dqdt=dqdt+(qrowr-qrow)/dt
        qrow=qrowr
      end where
      where (tauq < 1.e-03)
        dqldt=dqldt+(qlwcr-qlwc)/dt
        qlwc=qlwcr
      end where
      where (urow < 1.e-03) urow=urowr
      !
      dtndg=dtdt*real(yspday)
      dqndg=(dqdt+dqldt)*real(yspday)
      !
      !       * temperature at grid cell interfaces
      !
      where (taut(:,ilev) > 1.e-03) tfrow(:,ilev)=gtrow(:)
      do iz=ilev-1,1,-1
        where (taut(:,iz) > 1.e-03)
          wgt=(zf(:,iz)-zh(:,iz+1))/(zh(:,iz)-zh(:,iz+1))
          tfrow(:,iz)=wgt*throw(:,iz)+(1.-wgt)*throw(:,iz+1)
        end where
      end do
      !
      !       * ensure consistency for cloud fraction.
      !
      where (qlwc < 1.e-06) zclf=0.
      !
      !----------------------------------------------------------------------
      !       diagnose cloud liquid water effective radius.
      !----------------------------------------------------------------------
      !
      do iz=1,ilev
        where (cdnrow(:,iz) > 1. .and. qlwc(:,iz) > ysmall &
            .and. zclf(:,iz) > ysmall)
          !            beta(:,iz)=1.22+0.00084*cdnrow(:,iz)
          beta(:,iz)=1.18+0.00045*cdnrow(:,iz)
          !            beta(:,iz)=1.
          radeqv(:,iz)=beta(:,iz)*62.035*(qlwc(:,iz)*rhoa(:,iz)*1000. &
                        /(zclf(:,iz)*cdnrow(:,iz)))**(1./3.)
          radeqva(:,iz)=beta(:,iz)*62.035*(qcwa(:,iz)*rhoa(:,iz)*1000. &
                        /(cdnrow(:,iz)))**(1./3.)
        else where
          radeqv(:,iz)=0.
          radeqva(:,iz)=0.
        end where
      end do
      !----------------------------------------------------------------------
      !       copy pam results to output at specified output time interval.
      !----------------------------------------------------------------------
      !
      if (kxtra1) then
        vbcerow = vbcerow + vbcerox*saverad
        voaerow = voaerow + voaerox*saverad
        vaserow = vaserow + vaserox*saverad
        vsserow = vsserow + vsserox*saverad
        vmderow = vmderow + vmderox*saverad
        vbcwrow = vbcwrow + vbcwrox*saverad
        voawrow = voawrow + voawrox*saverad
        vaswrow = vaswrow + vaswrox*saverad
        vsswrow = vsswrow + vsswrox*saverad
        vmdwrow = vmdwrow + vmdwrox*saverad
        vbcgrow = vbcgrow + vbcgrox*saverad
        voagrow = voagrow + voagrox*saverad
        vasgrow = vasgrow + vasgrox*saverad
        vssgrow = vssgrow + vssgrox*saverad
        vmdgrow = vmdgrow + vmdgrox*saverad
        vbcdrow = vbcdrow + vbcdrox*saverad
        voadrow = voadrow + voadrox*saverad
        vasdrow = vasdrow + vasdrox*saverad
        vssdrow = vssdrow + vssdrox*saverad
        vmddrow = vmddrow + vmddrox*saverad
        !
        acasrow = acasrow + acasrox*saverad
        acoarow = acoarow + acoarox*saverad
        acbcrow = acbcrow + acbcrox*saverad
        acno3row = acno3row + acno3rox*saverad
        acnh4row = acnh4row + acnh4rox*saverad
        acssrow = acssrow + acssrox*saverad
        acmdrow = acmdrow + acmdrox*saverad
        acsltrow = acsltrow + acsltrox*saverad
        ntrow = ntrow + ntrox*saverad
        n20row = n20row + n20rox*saverad
        n50row = n50row + n50rox*saverad
        n100row = n100row + n100rox*saverad
        n200row = n200row + n200rox*saverad
        wtrow = wtrow + wtrox*saverad
        w20row = w20row + w20rox*saverad
        w50row = w50row + w50rox*saverad
        w100row = w100row + w100rox*saverad
        w200row = w200row + w200rox*saverad
        cc02row = cc02row + cc02rox*saverad
        cc04row = cc04row + cc04rox*saverad
        cc08row = cc08row + cc08rox*saverad
        cc16row = cc16row + cc16rox*saverad
        ssunrow = ssunrow + ssunrox*saverad
        vasirow = vasirow + vasirox*saverad
        vas1row = vas1row + vas1rox*saverad
        vas2row = vas2row + vas2rox*saverad
        vas3row = vas3row + vas3rox*saverad
      end if
      if (kxtra2) then
        sdnurow = sdnurow + sdnurox * saverad
        sdmarow = sdmarow + sdmarox * saverad
        sdacrow = sdacrow + sdacrox * saverad
        sdcorow = sdcorow + sdcorox * saverad
        sssnrow = sssnrow + sssnrox * saverad
        smdnrow = smdnrow + smdnrox * saverad
        sianrow = sianrow + sianrox * saverad
        sssmrow = sssmrow + sssmrox * saverad
        smdmrow = smdmrow + smdmrox * saverad
        sewmrow = sewmrow + sewmrox * saverad
        ssumrow = ssumrow + ssumrox * saverad
        socmrow = socmrow + socmrox * saverad
        sbcmrow = sbcmrow + sbcmrox * saverad
        siwmrow = siwmrow + siwmrox * saverad
      end if
      if (mod(it+modl%pltfq-1,modl%pltfq) == 0) then
        ity=ity+1
        if (ktime1) then
          atime(ity)=dim(ndtim)%val(it)
          call w1ddim('time1',atime,nstpo,ity,ity)
        end if
        if (kmetout) then
          flvt1(:,ity)=zclf(1,:)
          call w2dfld('clf',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=urow(1,:)
          call w2dfld('ua',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=throw(1,:)
          call w2dfld('ta',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=qrow(1,:)
          call w2dfld('rv',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=qlwc(1,:)
          call w2dfld('rl',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=rh(1,:)
          call w2dfld('relhum',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=rhc(1,:)
          call w2dfld('relhumclr',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=ri(1,:)
          call w2dfld('ri',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=rkm(1,:)
          call w2dfld('rkm',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt2(ilev+1,ity)=qlat(1)/rl*real(yspday)
          do iz=ilev,1,-1
            fac=grav/dp(1,iz)
            flvt2(iz,ity)=flvt2(iz+1,ity)-dqvdf(1,iz)/fac
          end do
          call w2dfld('rvflx',flvt2,ilev+1,nstpo,1,ilev+1,ity,ity)
          ft1(ity)=pcp(1)*real(yspday)
          call w1dfld('pr',ft1,nstpo,ity,ity)
          flvt1(:,ity)=clrfr(1,:)
          call w2dfld('frsclr',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=zmratep(1,:)
          call w2dfld('prrscld',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=zmlwc(1,:)
          call w2dfld('rlrscld',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=zfrain(1,:)
          call w2dfld('prclr',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=zfevap(1,:)
          call w2dfld('fprevapclr',flvt1,ilev,nstpo,1,ilev,ity,ity)
          ft1(ity)=qsens(1)
          call w1dfld('hfss',ft1,nstpo,ity,ity)
          ft1(ity)=qlat(1)
          call w1dfld('hfls',ft1,nstpo,ity,ity)
          ft1(ity)=zf(1,min(ilev,max(1,nint(pbltrow(1))-1)))
          call w1dfld('pblh',ft1,nstpo,ity,ity)
          flvt1(:,ity)=tvp(1,:)
          call w2dfld('tavp',flvt1,ilev,nstpo,1,ilev,ity,ity)
          ft1(ity)=0.
          do iz=ilev,1,-1
            fac=grav/dp(1,iz)
            !              ft1(ity)=ft1(ity)+(dqndg(1,iz)+dqvdf(1,iz))/fac
            ft1(ity)=ft1(ity)+(dqndg(1,iz))/fac
          end do
          call w1dfld('qfndg',ft1,nstpo,ity,ity)
          flvt1(:,ity)=dqndg(1,:)
          call w2dfld('drdtndg',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dtndg(1,:)
          call w2dfld('dtadtndg',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dqadv(1,:)
          call w2dfld('drdtadv',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dtadv(1,:)
          call w2dfld('dtadtadv',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dqvdf(1,:)
          call w2dfld('drdtvdf',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dtvdf(1,:)
          call w2dfld('dtadtvdf',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dqphs(1,:)
          call w2dfld('drdtphs',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=dtphs(1,:)
          call w2dfld('dtadtphs',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=radeqv(1,:)
          call w2dfld('cldreff',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=radeqva(1,:)
          call w2dfld('cldreffadiab',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=qcwa(1,:)
          call w2dfld('rladiab',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=rhoa(1,:)
          call w2dfld('rhoa',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=zcdnrow(1,:)*1.e-06
          call w2dfld('cldnc',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=rhoa(1,:)*qlwc(1,:)*1.e+03
          call w2dfld('clw',flvt1,ilev,nstpo,1,ilev,ity,ity)
          ft1(ity)=0.
          do l=1,ilev
            ft1(ity)=ft1(ity)+dp(1,l)*qlwc(1,l)*1.e+03/grav
          end do
          call w1dfld('clwp',ft1,nstpo,ity,ity)
          flvt1(:,ity)=tauq(1,:)
          call w2dfld('tauq',flvt1,ilev,nstpo,1,ilev,ity,ity)
        end if
        !
        !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
        !         * write tracer mixing ratios to output.
        !
        do n=1,ntrac
          flvt1n(:,ity,n)=xrow(1,:,n)
        end do
        call w3dfld('rtrac',flvt1n,ilev,nstpo,ntrac,1,ilev,ity,ity, &
                      1,ntrac)
        !
        !         * tracer mixing ratios for clear and cloudy sky.
        !
        do n=1,ntrac
          tmpscl=1.
          where (zclf < zcthr .and. (1.-zclf) < zcthr)
            where (sfrcrol(:,:,n) < -ysmall)
              tmpscl=-xrow(:,:,n)*(1.-zclf)/sfrcrol(:,:,n)
            else where (sfrcrol(:,:,n) > ysmall)
              tmpscl=xrow(:,:,n)*zclf/sfrcrol(:,:,n)
            else where
              tmpscl=0.
            end where
          end where
          tmpscl=max(min(tmpscl,1.),0.)
          sfrcrol(:,:,n)=tmpscl*sfrcrol(:,:,n)
          xarow(:,:,n)=xrow(:,:,n)
          xcrow(:,:,n)=xrow(:,:,n)
          where (zclf < zcthr .and. (1.-zclf) < zcthr)
            xarow(:,:,n)=xarow(:,:,n)+sfrcrol(:,:,n)/(1.-zclf)
            xcrow(:,:,n)=xcrow(:,:,n)-sfrcrol(:,:,n)/zclf
          end where
        end do
        !
        !         * write tracer mixing ratios for clear- and cloudy-sky to output.
        !
        do n=1,ntrac
          flvt1n(:,ity,n)=xarow(1,:,n)
        end do
        call w3dfld('rtracclr',flvt1n,ilev,nstpo,ntrac,1,ilev,ity,ity, &
                      1,ntrac)
        do n=1,ntrac
          flvt1n(:,ity,n)=xcrow(1,:,n)
        end do
        call w3dfld('rtraccld',flvt1n,ilev,nstpo,ntrac,1,ilev,ity,ity, &
                      1,ntrac)
        !
        !         * write instantaneous results at current time step to output.
        !
        ft1(ity)=vbcbrd(1)
        call w1dfld('loadbc',ft1,nstpo,ity,ity)
        ft1(ity)=voabrd(1)
        call w1dfld('loadoa',ft1,nstpo,ity,ity)
        ft1(ity)=vasbrd(1)
        call w1dfld('loadas',ft1,nstpo,ity,ity)
        ft1(ity)=vssbrd(1)
        call w1dfld('loadss',ft1,nstpo,ity,ity)
        ft1(ity)=vmdbrd(1)
        call w1dfld('loadmd',ft1,nstpo,ity,ity)
        ft1(ity)=vinn(1)
        call w1dfld('nloadint',ft1,nstpo,ity,ity)
        ft1(ity)=vssn(1)
        call w1dfld('nloadss',ft1,nstpo,ity,ity)
        ft1(ity)=vmdn(1)
        call w1dfld('nloadmd',ft1,nstpo,ity,ity)
        !
        flvt1(:,ity)=cbccnc(1,:)
        call w2dfld('concblkcarb',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=coacnc(1,:)
        call w2dfld('concorgcomp',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cascnc(1,:)
        call w2dfld('concsulfcomp',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cno3cnc(1,:)
        call w2dfld('concnitrate',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cnh4cnc(1,:)
        call w2dfld('concammonium',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=csscnc(1,:)
        call w2dfld('concseasalt',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cmdcnc(1,:)
        call w2dfld('concmindust',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=chno3cnc(1,:)
        call w2dfld('conchno3',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cnh3cnc(1,:)
        call w2dfld('concnh3',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=ch2so4cnc(1,:)
        call w2dfld('conch2so4',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=csoapcnc(1,:)
        call w2dfld('concsoap',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=aintf%tp(kintbc)%molw
        call w2dfld('molwblkcarb',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=aintf%tp(kintoc)%molw
        call w2dfld('molworgcomp',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=aintf%tp(kintso4)%molw
        call w2dfld('molwsulfcomp',flvt1,ilev,nstpo,1,ilev,ity,ity)
        if ( kintno3 > 0 ) then
          flvt1(:,ity)=aintf%tp(kintno3)%molw
        else
          flvt1(:,ity)=yna
        endif
        call w2dfld('molwnitrate',flvt1,ilev,nstpo,1,ilev,ity,ity)
        if ( kintnh4 > 0 ) then
          flvt1(:,ity)=aintf%tp(kintnh4)%molw
        else
          flvt1(:,ity)=yna
        endif
        call w2dfld('molwammonium',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=aintf%tp(kextss)%molw
        call w2dfld('molwseasalt',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=aintf%tp(kextmd)%molw
        call w2dfld('molwmindust',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cinn(1,:)
        call w2dfld('nconcint',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cssn(1,:)
        call w2dfld('nconcss',flvt1,ilev,nstpo,1,ilev,ity,ity)
        flvt1(:,ity)=cmdn(1,:)
        call w2dfld('nconcmd',flvt1,ilev,nstpo,1,ilev,ity,ity)
        !
        if (kxtra1) then
          ft1(ity)=vccnrow(1)
          call w1dfld('loadcldnci',ft1,nstpo,ity,ity)
          flvt1(:,ity)=ccnrow(1,:)
          call w2dfld('cldnci',flvt1,ilev,nstpo,1,ilev,ity,ity)
        end if
        if (kxtra2) then
          flvt1s(:,ity,:)=sssnrow(1,:,:)
          call w3dfld('nsdss',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=smdnrow(1,:,:)
          call w3dfld('nsdmd',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sianrow(1,:,:)
          call w3dfld('nsdint',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sdnurow(1,:,:)
          call w3dfld('nsd',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sdmarow(1,:,:)
          call w3dfld('msd',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sdcorow(1,:,:)
          call w3dfld('msdextdry',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sdacrow(1,:,:)
          call w3dfld('msdintdry',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sssmrow(1,:,:)
          call w3dfld('msdss',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=smdmrow(1,:,:)
          call w3dfld('msdmd',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sewmrow(1,:,:)
          call w3dfld('msdwatext',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=siwmrow(1,:,:)
          call w3dfld('msdwatint',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=ssumrow(1,:,:)
          call w3dfld('msdas',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=socmrow(1,:,:)
          call w3dfld('msdoa',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
          flvt1s(:,ity,:)=sbcmrow(1,:,:)
          call w3dfld('msdbc',flvt1s,ilev,nstpo,isdnum,1,ilev, &
                        ity,ity,1,isdnum)
        end if
        !
        ft1(ity)=dd4row(1)
        call w1dfld('dryso2',ft1,nstpo,ity,ity)
        ft1(ity)=dox4row(1)
        call w1dfld('oxso2oh',ft1,nstpo,ity,ity)
        ft1(ity)=doxdrow(1)
        call w1dfld('oxdmsoh',ft1,nstpo,ity,ity)
        ft1(ity)=noxdrow(1)
        call w1dfld('oxdmsno3',ft1,nstpo,ity,ity)
        ft1(ity)=aods(1,6)
        call w1dfld('od550aer',ft1,nstpo,ity,ity)
        ft1(ity)=abss(1,6)
        call w1dfld('abs550aer',ft1,nstpo,ity,ity)
        ft1(ity)=angstr(1,6)
        call w1dfld('angaer',ft1,nstpo,ity,ity)
        if (kxtra1) then
          ft1(ity)=vbcerow(1)
          call w1dfld('emibc',ft1,nstpo,ity,ity)
          ft1(ity)=voaerow(1)
          call w1dfld('emioa',ft1,nstpo,ity,ity)
          ft1(ity)=vaserow(1)
          call w1dfld('emias',ft1,nstpo,ity,ity)
          ft1(ity)=vsserow(1)
          call w1dfld('emiss',ft1,nstpo,ity,ity)
          ft1(ity)=vmderow(1)
          call w1dfld('emimd',ft1,nstpo,ity,ity)
          ft1(ity)=vbcwrow(1)
          call w1dfld('wetbcl',ft1,nstpo,ity,ity)
          ft1(ity)=voawrow(1)
          call w1dfld('wetoal',ft1,nstpo,ity,ity)
          ft1(ity)=vaswrow(1)
          call w1dfld('wetasl',ft1,nstpo,ity,ity)
          ft1(ity)=vsswrow(1)
          call w1dfld('wetssl',ft1,nstpo,ity,ity)
          ft1(ity)=vmdwrow(1)
          call w1dfld('wetmdl',ft1,nstpo,ity,ity)
          ft1(ity)=vbcgrow(1)
          call w1dfld('vgtpbc',ft1,nstpo,ity,ity)
          ft1(ity)=voagrow(1)
          call w1dfld('vgtpoa',ft1,nstpo,ity,ity)
          ft1(ity)=vasgrow(1)
          call w1dfld('vgtpas',ft1,nstpo,ity,ity)
          ft1(ity)=vssgrow(1)
          call w1dfld('vgtpss',ft1,nstpo,ity,ity)
          ft1(ity)=vmdgrow(1)
          call w1dfld('vgtpmd',ft1,nstpo,ity,ity)
          ft1(ity)=vbcdrow(1)
          call w1dfld('drybc',ft1,nstpo,ity,ity)
          ft1(ity)=voadrow(1)
          call w1dfld('dryoa',ft1,nstpo,ity,ity)
          ft1(ity)=vasdrow(1)
          call w1dfld('dryas',ft1,nstpo,ity,ity)
          ft1(ity)=vssdrow(1)
          call w1dfld('dryss',ft1,nstpo,ity,ity)
          ft1(ity)=vmddrow(1)
          call w1dfld('drymd',ft1,nstpo,ity,ity)
          ft1(ity)=vasirow(1)
          call w1dfld('incldasl',ft1,nstpo,ity,ity)
          ft1(ity)=vas1row(1)
          call w1dfld('wetasl1',ft1,nstpo,ity,ity)
          ft1(ity)=vas2row(1)
          call w1dfld('wetasl2',ft1,nstpo,ity,ity)
          ft1(ity)=vas3row(1)
          call w1dfld('wetasl3',ft1,nstpo,ity,ity)
          flvt1(:,ity)=acasrow(1,:)
          call w2dfld('concasulfcomp',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=acoarow(1,:)
          call w2dfld('concaorgcomp',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=acbcrow(1,:)
          call w2dfld('concablkcarb',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=acno3row(1,:)
          call w2dfld('concanitrate',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=acnh4row(1,:)
          call w2dfld('concaammonium',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=acssrow(1,:)
          call w2dfld('concaseasalt',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=acmdrow(1,:)
          call w2dfld('concamindust',flvt1,ilev,nstpo,1,ilev,ity,ity)
          do i=1,kints
            flvt1(:,ity)=acsltrow(1,:,i)
            k = pislti(i)
            acnamerow(i)=sltname(k)
            call w2dfld(trim(acnamerow(i)),flvt1,ilev,nstpo,1,ilev,ity,ity)
          end do
          flvt1(:,ity)=xfrcrow(1,:,1)
          call w2dfld('ratio_nh4_s_1',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=xfrcrow(1,:,2)
          call w2dfld('ratio_nh4_s_2',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=xfrcrow(1,:,3)
          call w2dfld('ratio_nh4_s_3',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=ntrow(1,:)
          call w2dfld('cn0',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=n20row(1,:)
          call w2dfld('cn20',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=n50row(1,:)
          call w2dfld('cn50',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=n100row(1,:)
          call w2dfld('cn100',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=n200row(1,:)
          call w2dfld('cn200',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=wtrow(1,:)
          call w2dfld('wcn0',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=w20row(1,:)
          call w2dfld('wcn20',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=w50row(1,:)
          call w2dfld('wcn50',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=w100row(1,:)
          call w2dfld('wcn100',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=w200row(1,:)
          call w2dfld('wcn200',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=cc02row(1,:)
          call w2dfld('ccnc02',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=cc04row(1,:)
          call w2dfld('ccnc04',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=cc08row(1,:)
          call w2dfld('ccnc08',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=cc16row(1,:)
          call w2dfld('ccnc16',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=scndrow(1,:)
          call w2dfld('gtpcndas',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=sncnrow(1,:)
          call w2dfld('gtpnclan',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=ssunrow(1,:)
          call w2dfld('gtpnclas',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=sgsprow(1,:)
          call w2dfld('gppsa',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=rcrirow(1,:)
          call w2dfld('rcrit',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=supsrow(1,:)
          call w2dfld('supmax',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=henrrow(1,:)
          call w2dfld('henr',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=o3frrow(1,:)
          call w2dfld('fo3',flvt1,ilev,nstpo,1,ilev,ity,ity)
          flvt1(:,ity)=h2o2frrow(1,:)
          call w2dfld('fhp',flvt1,ilev,nstpo,1,ilev,ity,ity)
        end if
        if (kxtra1) then
          vbcerow = 0.
          voaerow = 0.
          vaserow = 0.
          vsserow = 0.
          vmderow = 0.
          vbcwrow = 0.
          voawrow = 0.
          vaswrow = 0.
          vsswrow = 0.
          vmdwrow = 0.
          vbcgrow = 0.
          voagrow = 0.
          vasgrow = 0.
          vssgrow = 0.
          vmdgrow = 0.
          vbcdrow = 0.
          voadrow = 0.
          vasdrow = 0.
          vssdrow = 0.
          vmddrow = 0.
          !
          acasrow = 0.
          acoarow = 0.
          acbcrow = 0.
          acno3row = 0.
          acnh4row = 0.
          acssrow = 0.
          acmdrow = 0.
          acsltrow = 0.
          ntrow = 0.
          n20row = 0.
          n50row = 0.
          n100row = 0.
          n200row = 0.
          wtrow = 0.
          w20row = 0.
          w50row = 0.
          w100row = 0.
          w200row = 0.
          cc02row = 0.
          cc04row = 0.
          cc08row = 0.
          cc16row = 0.
          ssunrow = 0.
          vasirow = 0.
          vas1row = 0.
          vas2row = 0.
          vas3row = 0.
        end if
        if (kxtra2) then
          sdnurow = 0.
          sdmarow = 0.
          sdacrow = 0.
          sdcorow = 0.
          sssnrow = 0.
          smdnrow = 0.
          sianrow = 0.
          sssmrow = 0.
          smdmrow = 0.
          sewmrow = 0.
          ssumrow = 0.
          socmrow = 0.
          sbcmrow = 0.
          siwmrow = 0.
        end if
        !
        !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
      end if
    end do
    !----------------------------------------------------------------------
    !     * copy final results of pam simulation. these fields will
    !     * be needed for model restarts.
    !
    write(6,'(A26)') 'WRITING OF MODEL OUTPUT...'
    !
    !     * write initial prognostic fields to restart file.
    !
    call w0dfldrs('tstep',real(0))
    call w0dfldrs('ustar',ustar(1))
    flv=urow(1,:)
    call w1dfldrs('ua',flv,ilev)
    flv=throw(1,:)
    call w1dfldrs('ta',flv,ilev)
    flv=qrow(1,:)
    call w1dfldrs('rv',flv,ilev)
    flv=qlwc(1,:)
    call w1dfldrs('rl',flv,ilev)
    flv=zclf(1,:)
    call w1dfldrs('clf',flv,ilev)
    flv=zcdnrow(1,:)
    call w1dfldrs('cldnc',flv,ilev)
    flv=ri(1,:)
    call w1dfldrs('ri',flv,ilev)
    call w0dfldrs('indpbl',pbltrow(1))
    !
    !> >>> * AEROSOL * >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    !
    flvn=xrow(1,:,:)
    call w2dfldrs('rtrac',flvn,ilev,ntrac)
    flvn=sfrcrol(1,:,:)
    call w2dfldrs('strac',flvn,ilev,ntrac)
    !
    !     * pla work fields.
    !
    call w1dfldrs('oidn',oidnrow(1,:),ilev)
    call w1dfldrs('oirc',oircrow(1,:),ilev)
    call w1dfldrs('svvb',svvbrow(1,:),ilev)
    call w1dfldrs('divb',divbrow(1,:),ilev)
    call w1dfldrs('rivb',rivbrow(1,:),ilev)
    call w2dfldrs('oedn',oednrow(1,:,:),ilev,kextt)
    call w2dfldrs('oerc',oercrow(1,:,:),ilev,kextt)
    call w2dfldrs('devb',devbrow(1,:,:),ilev,kextt)
    call w2dfldrs('revb',revbrow(1,:,:),ilev,kextt)
    call w1dfldrs('svmb',svmbrow(1,:),ilev)
    call w1dfldrs('svcb',svcbrow(1,:),ilev)
    call w1dfldrs('dimb',dimbrow(1,:),ilev)
    call w1dfldrs('dicb',dicbrow(1,:),ilev)
    call w1dfldrs('rimb',rimbrow(1,:),ilev)
    call w1dfldrs('ricb',ricbrow(1,:),ilev)
    call w2dfldrs('demb',dembrow(1,:,:),ilev,kextt)
    call w2dfldrs('decb',decbrow(1,:,:),ilev,kextt)
    call w2dfldrs('remb',rembrow(1,:,:),ilev,kextt)
    call w2dfldrs('recb',recbrow(1,:,:),ilev,kextt)
    !
    !     * pla extra diagnostic fields.
    !
    if (kxtra1) then
      call w0dfldrs('emibc',vbcerow(1))
      call w0dfldrs('emioa',voaerow(1))
      call w0dfldrs('emias',vaserow(1))
      call w0dfldrs('emiss',vsserow(1))
      call w0dfldrs('emimd',vmderow(1))
      call w0dfldrs('wetbcl',vbcwrow(1))
      call w0dfldrs('wetoal',voawrow(1))
      call w0dfldrs('wetasl',vaswrow(1))
      call w0dfldrs('wetssl',vsswrow(1))
      call w0dfldrs('wetmdl',vmdwrow(1))
      call w0dfldrs('drybc',vbcdrow(1))
      call w0dfldrs('dryoa',voadrow(1))
      call w0dfldrs('dryas',vasdrow(1))
      call w0dfldrs('dryss',vssdrow(1))
      call w0dfldrs('drymd',vmddrow(1))
      call w0dfldrs('vgtpbc',vbcgrow(1))
      call w0dfldrs('vgtpoa',voagrow(1))
      call w0dfldrs('vgtpas',vasgrow(1))
      call w0dfldrs('vgtpss',vssgrow(1))
      call w0dfldrs('vgtpmd',vmdgrow(1))
      call w0dfldrs('wetasl1',vas1row(1))
      call w0dfldrs('wetasl2',vas2row(1))
      call w0dfldrs('wetasl3',vas3row(1))
      call w0dfldrs('incldasl',vasirow(1))
      call w0dfldrs('vnuclas',vasnrow(1))
      call w0dfldrs('vnucln',vncnrow(1))
      call w0dfldrs('vcondas',vscdrow(1))
      call w0dfldrs('vgppsa',vgsprow(1))
      call w0dfldrs('emimdacc',defarow(1))
      call w0dfldrs('emimdcoa',defcrow(1))
      call w0dfldrs('emimdcoz',defzrow(1))
      flv=ssunrow(1,:)
      call w1dfldrs('nuclas',flv,ilev)
      flv=sncnrow(1,:)
      call w1dfldrs('nucln',flv,ilev)
      flv=scndrow(1,:)
      call w1dfldrs('condas',flv,ilev)
      flv=sgsprow(1,:)
      call w1dfldrs('gppsa',flv,ilev)
      flv=acasrow(1,:)
      call w1dfldrs('concasulfcomp',flv,ilev)
      flv=acoarow(1,:)
      call w1dfldrs('concaorgcomp',flv,ilev)
      flv=acbcrow(1,:)
      call w1dfldrs('concablkcarb',flv,ilev)
      flv=acno3row(1,:)
      call w1dfldrs('concanitrate',flv,ilev)
      flv=acnh4row(1,:)
      call w1dfldrs('concaammonium',flv,ilev)
      flv=acssrow(1,:)
      call w1dfldrs('concaseasalt',flv,ilev)
      flv=acmdrow(1,:)
      call w1dfldrs('concamindust',flv,ilev)
      do i=1,kints
        k = pislti(i)
        acnamerow(i)=sltname(k)
        flv=acsltrow(1,:,i)
        call w1dfldrs(trim(acnamerow(i)),flv,ilev)
      end do
      call w1dfldrs('ratio_nh4_s_1',xfrcrow(:,:,1),ilev)
      call w1dfldrs('ratio_nh4_s_2',xfrcrow(:,:,1),ilev)
      call w1dfldrs('ratio_nh4_s_3',xfrcrow(:,:,1),ilev)
      flv=ntrow(1,:)
      call w1dfldrs('cn0',flv,ilev)
      flv=n20row(1,:)
      call w1dfldrs('cn20',flv,ilev)
      flv=n50row(1,:)
      call w1dfldrs('cn50',flv,ilev)
      flv=n100row(1,:)
      call w1dfldrs('cn100',flv,ilev)
      flv=n200row(1,:)
      call w1dfldrs('cn200',flv,ilev)
      flv=wtrow(1,:)
      call w1dfldrs('wcn0',flv,ilev)
      flv=w20row(1,:)
      call w1dfldrs('wcn20',flv,ilev)
      flv=w50row(1,:)
      call w1dfldrs('wcn50',flv,ilev)
      flv=w100row(1,:)
      call w1dfldrs('wcn100',flv,ilev)
      flv=w200row(1,:)
      call w1dfldrs('wcn200',flv,ilev)
      flv=cc02row(1,:)
      call w1dfldrs('ccnc02',flv,ilev)
      flv=cc04row(1,:)
      call w1dfldrs('ccnc04',flv,ilev)
      flv=cc08row(1,:)
      call w1dfldrs('ccnc08',flv,ilev)
      flv=cc16row(1,:)
      call w1dfldrs('ccnc16',flv,ilev)
    end if
    if (kxtra2) then
      call w0dfldrs('vresn1',vrn1row(1))
      call w0dfldrs('vresn2',vrn2row(1))
      call w0dfldrs('vresn3',vrn3row(1))
      call w0dfldrs('vresm1',vrm1row(1))
      call w0dfldrs('vresm2',vrm2row(1))
      call w0dfldrs('vresm3',vrm3row(1))
      flv=cornrow(1,:)
      call w1dfldrs('resn',flv,ilev)
      flv=cormrow(1,:)
      call w1dfldrs('resm',flv,ilev)
      flv=rsn1row(1,:)
      call w1dfldrs('resn1',flv,ilev)
      flv=rsn2row(1,:)
      call w1dfldrs('resn2',flv,ilev)
      flv=rsn3row(1,:)
      call w1dfldrs('resn3',flv,ilev)
      flv=rsm1row(1,:)
      call w1dfldrs('resm1',flv,ilev)
      flv=rsm2row(1,:)
      call w1dfldrs('resm2',flv,ilev)
      flv=rsm3row(1,:)
      call w1dfldrs('resm3',flv,ilev)
      flv=sdvlrow(1,:)
      call w1dfldrs('vsdvl',flv,isdiag)
      flv=defxrow(1,:)
      call w1dfldrs('defxmd',flv,isdiag)
      flv=defnrow(1,:)
      call w1dfldrs('defnmd',flv,isdiag)
      flv=dmacrow(1,:)
      call w1dfldrs('diagmd1',flv,isdust)
      flv=dmcorow(1,:)
      call w1dfldrs('diagmd2',flv,isdust)
      flv=dnacrow(1,:)
      call w1dfldrs('diagmdn1',flv,isdust)
      flv=dncorow(1,:)
      call w1dfldrs('diagmdn2',flv,isdust)
    end if
    if (lsvdust) then
      call w0dfldrs('dumask',dmskrow(1))
    end if
    !
    !< <<< * AEROSOL * <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    !
    !-----------------------------------------------------------------------
    !     * write restart information to output file.
    !
    cfilr=trim(cfile)//'_tfin'
    call wncdatrs(cfilr)
    !
    !-----------------------------------------------------------------------
    !     * write pam time-dependent diagnostic results to output file.
    !
    cfilb=trim(cfile)//'_out'
    call wncdat(cfilb)
    !
  end program driver_pam
