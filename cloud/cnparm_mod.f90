!>\file 
!>\brief Parameters for CCN calculations, relevant to tabulated growth
!>       data.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE CNPARM
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
!
      USE CNPARMB
!
      IMPLICIT NONE
!
      INTEGER :: IRDP,IBTMAX,INA
      REAL, ALLOCATABLE, DIMENSION(:) :: RATP,BSCP
      REAL, ALLOCATABLE, DIMENSION(:) :: BSMINP,BSMAXP,BSMINN,BSMAXN
      REAL, ALLOCATABLE, DIMENSION(:) :: XPMIN,XPMAX,RPMIN,RPMAX
      TYPE(PNTDP), ALLOCATABLE, DIMENSION(:) :: RGB
      TYPE(REG), ALLOCATABLE, DIMENSION(:) :: RGPN
      TYPE SPCLP
        INTEGER :: IBS
        REAL :: XP,TP,BS
      END TYPE SPCLP
      TYPE(SPCLP), ALLOCATABLE, DIMENSION(:) :: SPP
      REAL, ALLOCATABLE, DIMENSION(:) :: XPPNT,XPDER,TPPNT,TPDER, &
                                         XPPNTL,XPPNTU,XPDERL,XPDERU, &
                                         RBSB
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: IDPU,IDPL,IDBSB
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:,:) :: IDPD
!
      REAL, PARAMETER :: YPI = 3.141592653589793
      REAL, PARAMETER :: YSMALL=9.E-30
      REAL, PARAMETER :: SQRT2=1.414213562373095
      REAL, PARAMETER :: SQRT2P3=SQRT2**3
      REAL, PARAMETER :: YNA=-99999.
      INTEGER, PARAMETER :: ILARGE= 9999999
      INTEGER, PARAMETER :: ISMALL=-9999999
      INTEGER, PARAMETER :: IREG=5
      INTEGER, PARAMETER :: IDEF=-1
!
      REAL :: YLARGE
!
      END MODULE CNPARM
