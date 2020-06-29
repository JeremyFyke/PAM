!>\file 
!>\brief Brownian coagulation coefficient (kernel) for aerosol coagulation
!        calculations.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE COADAT
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * MAY 7/2009 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      INTEGER :: IDA,IDB,IDC,IDD
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: CKER
      REAL, ALLOCATABLE, DIMENSION(:) :: CPRE
      REAL, ALLOCATABLE, DIMENSION(:) :: CTEM
      REAL, ALLOCATABLE, DIMENSION(:) :: CPHI
!
      END MODULE COADAT
