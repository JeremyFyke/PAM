      MODULE MBNDS
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BASIC ARRAYS FOR CHARACTERIZATION OF LEFT AND RIGHT BOUNDARIES
!     FOR SOME DATA STRUCTURES.
!
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
      TYPE BNDS
        REAL :: VL,VR
      END TYPE BNDS
      TYPE BNDSP
        REAL, POINTER :: VL,VR
      END TYPE BNDSP
!
      END MODULE MBNDS
