!>\file 
!>\brief Arrays for model input/output of basic aerosol properties.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE SDPIO
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT NONE 
!
      INTEGER, PARAMETER :: ISMAX = 16     ! MAXIMUM NUMBER OF SECTIONS
      INTEGER, PARAMETER :: KMAX  = 16     ! MAXIMUM NUMBER OF AEROSOL TYPES
      TYPE TEXTTIO
        INTEGER :: ISEC
        REAL :: RADB,DENS,MOLW,NUIO,DPST,KAPPA,STICK
        CHARACTER(LEN=20) :: NAME
        REAL, DIMENSION(ISMAX) :: PSIM
      END TYPE TEXTTIO
      TYPE TEXTIO
        TYPE(TEXTTIO), DIMENSION(KMAX) :: TP
      END TYPE TEXTIO
      TYPE(TEXTIO) :: AEXT
      TYPE TINTTIO
        INTEGER :: ISCB,ISCE
        REAL :: DENS,MOLW,NUIO,KAPPA
        CHARACTER(LEN=20) :: NAME
      END TYPE TINTTIO
      TYPE TINTIO
        INTEGER :: ISEC
        REAL :: RADB,DPST,STICK
        REAL, DIMENSION(ISMAX) :: PSIM
        TYPE(TINTTIO), DIMENSION(KMAX) :: TP
      END TYPE TINTIO
      TYPE(TINTIO) :: AINT
!
      END MODULE SDPIO
