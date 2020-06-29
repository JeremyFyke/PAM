!>\file 
!>\brief Temporary arrays for input of tabulated growth data.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE SDTMP
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT NONE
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
