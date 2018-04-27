      MODULE SDTMP
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     TEMPORARY ARRAYS FOR INPUT OF TABULATED GROWTH DATA.
!
!     HISTORY:
!     --------
!     * AUG 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
      TYPE TBLTMP
        INTEGER :: IDR,IDP,IDRM,IDPM
        REAL :: DPSTAR0,YNDEF
        REAL, ALLOCATABLE, DIMENSION(:,:) :: PHIP,DPHIP,PHIN,DPHIN
        REAL, ALLOCATABLE, DIMENSION(:) :: PSIP,PSIN,RAT
      END TYPE TBLTMP
      TYPE(TBLTMP), ALLOCATABLE, DIMENSION(:) :: TBLT
!
      END MODULE SDTMP
