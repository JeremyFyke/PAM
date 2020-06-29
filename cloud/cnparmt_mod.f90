!>\file 
!>\brief Basic temporary work parameters for CCN calculations, relevant
!>       to tabulated growth data.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE CNPARMT
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT NONE
!
      TYPE REGO
        INTEGER :: IBT,IRT
        REAL, ALLOCATABLE, DIMENSION(:,:) :: BS
        REAL, ALLOCATABLE, DIMENSION(:,:,:) :: XP,TP
      END TYPE REGO
      TYPE(REGO), ALLOCATABLE, DIMENSION(:) :: RGPNO
      TYPE PNTDPT
        REAL, ALLOCATABLE, DIMENSION(:) :: PNTL,DERL,PNTU,DERU
      END TYPE PNTDPT
      TYPE(PNTDPT), ALLOCATABLE, DIMENSION(:) :: RGBT
      TYPE REGT
        LOGICAL, ALLOCATABLE, DIMENSION(:,:,:) :: ICHKB
        INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: IPLNKA,IPLNKB, &
                                                  ISLNKA,ISLNKB
        INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IPL,IPU,IPD,IPM,IPLNKI, &
                                                IPNL
      END TYPE REGT
      TYPE(REGT), ALLOCATABLE, DIMENSION(:) :: ITMP
!
      END MODULE CNPARMT
