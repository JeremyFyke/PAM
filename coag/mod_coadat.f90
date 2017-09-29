      MODULE COADAT
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BROWNIAN COAGULATION COEFFICIENT (KERNEL) FOR AEROSOL COAGULATION
!     CALCULATIONS.
!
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
