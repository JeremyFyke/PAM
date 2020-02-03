      MODULE DUPARM1
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BASIC CONSTANTS AND ARRAYS FOR DUST EMISSION.
!
!     HISTORY:
!     --------
!
!     * Feb 03/2015 - K. VONSALZEN. UMIN INCREASED FROM 21 TO 55 FOR GCM18.
!     * NOV 14/2013 - M.LAZARE. CUSCPLA DECLARED (VALUE SET IN PHYSICS).
!     * APR 25/2013 - K. VONSALZEN/M.LAZARE. CUSCALE REMOVED
!     *               SO THAT BULK AND PLA BOTH SUPPORTED (IN
!     *               CONJUNCTION WITH OTHER CHANGED ROUTINES.
!     * AUG 10/2007 - Y. PENG   NEW.
!-----------------------------------------------------------------------
!
        IMPLICIT NONE
!
!       * array dimensions
!
        INTEGER, PARAMETER :: NTRACE=8            ! NUMBER OF TRACERS
        INTEGER, PARAMETER :: NBIN=24             ! NUMBER OF BINS PER TRACER
        INTEGER, PARAMETER :: NCLASS=NTRACE*NBIN  ! NUMBER OF PARTICLE CLASSES
        INTEGER, PARAMETER :: NATS=17             ! NUMBER OF SOIL TYPES
        INTEGER, PARAMETER :: NMODE=4             ! NUMBER OF SOIL POPULATION MODE
        INTEGER, PARAMETER :: NSPE=NMODE*3+2
!
!       * size indices for accu. and coarse modes /cutoff radius between AI and CI is 0.68um, cutoff
!
        INTEGER, PARAMETER :: MINAI = 1
        INTEGER, PARAMETER :: MAXAI = 3
        INTEGER, PARAMETER :: MINCI = 4
        INTEGER, PARAMETER :: MAXCI = 6
!
!       * tuning parameter for pla dust
!       * (scale factor for wind stress threshold).
!
        REAL, PARAMETER :: CUSCPLA = 1.45               ! was 0.9 in SCM
!
!       * soil particle size parameters (cm) /midified for GCM16 and PLA (0.05~54.83um)
!
        REAL, PARAMETER :: DMIN = 0.00001               ! MINIMUM PARTICULES DIAMETER [CM]
        REAL, PARAMETER :: DMAX = 0.011                 ! MAXIMUM PARTICULES DIAMETER [CM]
        REAL, PARAMETER :: DSTEP = 0.0365               ! DIAMETER INCREMENT [CM]
!
!       * Reynolds constants and threshold value
!
        REAL, PARAMETER :: A_RNOLDS = 1331.647
        REAL, PARAMETER :: B_RNOLDS = 0.38194
        REAL, PARAMETER :: X_RNOLDS = 1.561228
        REAL, PARAMETER :: D_THRSLD = 0.00000231
!
!       * air and soil particle density (g/cm3)
!
        REAL, PARAMETER :: ROA = 0.001227
        REAL, PARAMETER :: ROP = 2.65
!
        REAL, PARAMETER :: UMIN = 55.       ! MINIMUM THRESHOLD FRICTION WIND SPEED [CM/S]
!
        REAL, PARAMETER :: VK = 0.4         ! VON KARMAN CONSTANT
!
!       * efficient fraction
!
        REAL, PARAMETER :: AEFF = 0.35
        REAL, PARAMETER :: XEFF = 10.
!
        REAL, PARAMETER :: ZZ = 1000.       ! WIND MEASURE HEIGHT [CM]
!
!       * surface roughness related parameters
!
        REAL, PARAMETER :: Z0S = 0.001
        REAL, PARAMETER :: Z01 = 0.001
        REAL, PARAMETER :: Z02 = 0.001
!
        REAL, PARAMETER :: PI = 3.141592653589793
        REAL, PARAMETER :: GRAVI = 9.8*100. ! GRAVITY ACCELERATION IN [CM/S2]
!
        REAL, PARAMETER :: W0 = 0.25        ! SOIL MOISTURE THRESHOLD FOR CCCMABF=.TRUE.
!        REAL, PARAMETER :: W0 = 0.99        ! SOIL MOISTURE THRESHOLD FOR CCCMABF=.FALSE.
        LOGICAL         :: CCCMABF = .TRUE. ! USE CCCMA BARE SOIL FRACTION OR NOT
!
!      * SOIL TYPE DATA
!
!      SOLSPE --> SOIL CARACTERISTICS:
!      ZOBLER texture classes
!      SOLSPE: for 4 populations : values = 3*(Dmed sig p);
!                                          ratio of fluxes;
!                                          residual moisture
!      Populations: Coarse sand, medium/fine sand, Silt, Clay
!
!       soil type 1 : Coarse
!       soil type 2 : Medium
!       soil type 3 : Fine
!       soil type 4 : Coarse Medium
!       soil type 5 : Coarse Fine
!       soil type 6 : Medium Fine
!       soil type 7 : Coarse_dp, Medium_dp, Fine
!       soil type 8 : Organic
!       soil type 9 : Ice
!       soil type 10 : Potential Lakes (additional)
!       soil type 11 : Potential Lakes (clay)
!       soil type 12 : Potential Lakes Australia
!
        REAL,  DIMENSION(NSPE,NATS) :: SOLSPE
!
        DATA SOLSPE / &
           0.0707, 2.0, 0.43, 0.0158, 2.0, 0.40, 0.0015, &
           2.0, 0.17, 0.0002, 2.0, 0.00, 2.1e-06, 0.20, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.37, 0.0015, &
           2.0, 0.33, 0.0002, 2.0, 0.30, 4.0e-06, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0015, &
           2.0, 0.33, 0.0002, 2.0, 0.67, 1.0e-07, 0.50, &
           0.0707, 2.0, 0.10, 0.0158, 2.0, 0.50, 0.0015, &
           2.0, 0.20, 0.0002, 2.0, 0.20, 2.7e-06, 0.23, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.50, 0.0015, &
           2.0, 0.12, 0.0002, 2.0, 0.38, 2.8e-06, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.27, 0.0015, &
           2.0, 0.25, 0.0002, 2.0, 0.48, 1.0e-07, 0.36, &
           0.0707, 2.0, 0.23, 0.0158, 2.0, 0.23, 0.0015, &
           2.0, 0.19, 0.0002, 2.0, 0.35, 2.5e-06, 0.25, &
           0.0707, 2.0, 0.25, 0.0158, 2.0, 0.25, 0.0015, &
           2.0, 0.25, 0.0002, 2.0, 0.25, 0.0e-00, 0.50, &
           0.0707, 2.0, 0.25, 0.0158, 2.0, 0.25, 0.0015, &
           2.0, 0.25, 0.0002, 2.0, 0.25, 0.0e-00, 0.50, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0015, &
           2.0, 1.00, 0.0002, 2.0, 0.00, 1.0e-05, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0015, &
           2.0, 0.00, 0.0002, 2.0, 1.00, 1.0e-05, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0027, &
           2.0, 1.00, 0.0002, 2.0, 0.00, 1.0e-05, 0.25, &
           0.0442, 1.5, 0.03, 0.0084, 1.5, 0.85, 0.0015, &
           2.0, 0.11, 0.0002, 2.0, 0.02, 1.9e-06, 0.12, &
           0.0450, 1.5, 0.00, 0.0070, 1.5, 0.33, 0.0015, &
           2.0, 0.50, 0.0002, 2.0, 0.17, 1.9e-04, 0.15, &
           0.0457, 1.8, 0.31, 0.0086, 1.5, 0.22, 0.0015, &
           2.0, 0.34, 0.0002, 2.0, 0.12, 3.9e-05, 0.13, &
           0.0293, 1.8, 0.39, 0.0090, 1.5, 0.16, 0.0015, &
           2.0, 0.35, 0.0002, 2.0, 0.10, 3.1e-05, 0.13, &
           0.0305, 1.5, 0.46, 0.0101, 1.5, 0.41, 0.0015, &
           2.0, 0.10, 0.0002, 2.0, 0.03, 2.8e-06, 0.12/
!
      END MODULE DUPARM1
