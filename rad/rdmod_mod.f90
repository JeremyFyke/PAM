!>    \file
!>    \brief Radiative properties
!!    
!!    @authors K. von Salzen and J. Li
!
!-----------------------------------------------------------------------
      MODULE RDMOD
!
      IMPLICIT NONE
!
      INTEGER, PARAMETER  :: NBS = 4, NBL = 9, NH = 7, NR = 11, &
                             NV = 5, NF1 = 11, NF2 = 13, &
                             NHS = 11, NRS = 6, NVS = 3, &
                             IDIM2=NHS*NRS*NVS
!
      REAL, DIMENSION(IDIM2,5) :: SGT2, SOMGT2
      REAL, DIMENSION(IDIM2,6) :: SEXTT2
      REAL, DIMENSION(IDIM2,9) :: SABST2
!
      END MODULE RDMOD
