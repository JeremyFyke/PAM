      MODULE CNPARMB
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BASIC PARAMETERS FOR CCN CALCULATIONS, RELEVANT TO TABULATED
!     GROWTH DATA.
!
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
      TYPE PNTDP
        INTEGER :: IBT
        LOGICAL, ALLOCATABLE, DIMENSION(:) :: FLG
        REAL, ALLOCATABLE, DIMENSION(:) :: BSBMIN,BSBMAX
        REAL, ALLOCATABLE, DIMENSION(:,:) :: BSB,PNTL,DERL,PNTU,DERU
      END TYPE PNTDP
      TYPE PNTDS
        REAL, ALLOCATABLE, DIMENSION(:)  :: PNT,DER
      END TYPE PNTDS
      TYPE REG
        INTEGER :: IBT
        LOGICAL, ALLOCATABLE, DIMENSION(:,:) :: KOPEN
        INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IPNTS
        TYPE(PNTDS), ALLOCATABLE, DIMENSION(:,:) :: XP,TP
      END TYPE REG
!
      END MODULE CNPARMB
