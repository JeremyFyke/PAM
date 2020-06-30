!>\file 
!>\brief Basic arrays for characterization of left and right boundaries
!>       for some data structures.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE MBNDS
!
      IMPLICIT NONE 
!
      TYPE BNDS
        REAL :: VL,VR
      END TYPE BNDS
      TYPE BNDSP
        REAL, POINTER :: VL,VR
      END TYPE BNDSP
!
      END MODULE MBNDS
