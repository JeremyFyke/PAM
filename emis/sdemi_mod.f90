!>    \file
!>
!>    \brief Parameters for primary aerosol emissions.
!>
!>    \author K. von Salzen
!      
!-----------------------------------------------------------------------
      MODULE SDEMI
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * MAR  9/2009 - K.VONSALZEN   NEW.
!-----------------------------------------------------------------------
!
      IMPLICIT NONE 
!
!     * EMISSION PARAMETER ARRAYS.
!
      TYPE INIEP
        REAL :: RADMS,SIGMS,CNVEFF
      END TYPE INIEP
      TYPE(INIEP) :: OCE1,OCE2,OCE3,OCE4
      TYPE(INIEP) :: BCE1,BCE2,BCE3,BCE4
      TYPE(INIEP) :: SUE1,SUE2,SUE3,SUE4
      TYPE PLAEP
        REAL :: PHI0,PSI
        REAL, ALLOCATABLE, DIMENSION(:) :: EFMAS, EFNUM
      END TYPE PLAEP
      TYPE(PLAEP) :: PEOCT1,PEOCT2,PEOCT3,PEOCT4
      TYPE(PLAEP) :: PEBCT1,PEBCT2,PEBCT3,PEBCT4
      TYPE(PLAEP) :: PESUT1,PESUT2,PESUT3,PESUT4
      TYPE(PLAEP) :: PIOCT1,PIOCT2,PIOCT3,PIOCT4
      TYPE(PLAEP) :: PIBCT1,PIBCT2,PIBCT3,PIBCT4
      TYPE(PLAEP) :: PISUT1,PISUT2,PISUT3,PISUT4
!
      END MODULE SDEMI
