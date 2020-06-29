!>    \file
!> 
!>    \brief Basic constants and arrays for dust emission.
!> 
!>    \authors
!>    K. von Salzen, M. Lazare, and Y. Peng
!
!-----------------------------------------------------------------------
      MODULE DUPARM1
!-----------------------------------------------------------------------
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
        INTEGER, PARAMETER :: NTRACE=8            !< Number of tracers
        INTEGER, PARAMETER :: NBIN=24             !< Number of bins per tracer
        INTEGER, PARAMETER :: NCLASS=NTRACE*NBIN  !< Number of particle classes
        INTEGER, PARAMETER :: NATS=17             !< Number of soil types
        INTEGER, PARAMETER :: NMODE=4             !< Number of soil population modes
        INTEGER, PARAMETER :: NSPE=NMODE*3+2      !< NMODE*3+2
!
!       Size indices for accumulations and coarse modes /cutoff radius between AI and CI is 0.68um, cutoff
!
        INTEGER, PARAMETER :: MINAI = 1 !< Min size index for accumulation mode
        INTEGER, PARAMETER :: MAXAI = 3 !< Max size index for accumulation mode 
        INTEGER, PARAMETER :: MINCI = 4 !< Min size index for coarse mode 
        INTEGER, PARAMETER :: MAXCI = 6 !< Max size index for coarse mode
!
!==================================================================
! PHYSICAL (ADJUSTABLE) PARAMETERS
!
        REAL, PARAMETER :: CUSCPLA = 1.45 !< tuning parameter for pla dust (scale factor for wind stress threshold)
                                          !< was 0.9 in SCM
!
!==================================================================
!       Soil particle size parameters (cm) /midified for GCM16 and PLA (0.05~54.83um)
!
        REAL, PARAMETER :: DMIN = 0.00001 !< Minimum particules diameter \f$[cm]\f$
        REAL, PARAMETER :: DMAX = 0.011   !< Maximum particules diameter \f$[cm]\f$
        REAL, PARAMETER :: DSTEP = 0.0365 !< Diameter increment \f$[cm]\f$
!
!       * Reynolds constants and threshold value
!
        REAL, PARAMETER :: A_RNOLDS = 1331.647   !< Reynolds A constant
        REAL, PARAMETER :: B_RNOLDS = 0.38194    !< Reynolds B constant
        REAL, PARAMETER :: X_RNOLDS = 1.561228   !< Reynolds X constant
        REAL, PARAMETER :: D_THRSLD = 0.00000231 !< Reynolds threshold
!
!       * air and soil particle density (g/cm3)
!
        REAL, PARAMETER :: ROA = 0.001227 !< Air density \f$[g/cm^3]\f$
        REAL, PARAMETER :: ROP = 2.65     !< Soil particle density \f$[g/cm^3]\f$
!
        REAL, PARAMETER :: UMIN = 55.     !< Minimum threshold friction wind speed \f$[cm/sec]\f$
!
        REAL, PARAMETER :: VK = 0.4       !< von Karman constant
!
!       * efficient fraction
!
        REAL, PARAMETER :: AEFF = 0.35    !< Efficient fraction  
        REAL, PARAMETER :: XEFF = 10.     !< Efficient fraction
!
        REAL, PARAMETER :: ZZ = 1000.     !< Wind measureiment height \f$[cm]\f$
!
!       * surface roughness related parameters
!
        REAL, PARAMETER :: Z0S = 0.001 !< Surface roughness related parameter
        REAL, PARAMETER :: Z01 = 0.001 !< Surface roughness related parameter
        REAL, PARAMETER :: Z02 = 0.001 !< Surface roughness related parameter
!
        REAL, PARAMETER :: PI = 3.141592653589793 !< Pi
        REAL, PARAMETER :: GRAVI = 9.8*100. !< Gravitational acceleration in \f$[cm/s^2]\f$
!
        REAL, PARAMETER :: W0 = 0.25        !< Soil moisture threshold for CCCMABF=.TRUE.
!        REAL, PARAMETER :: W0 = 0.99        ! SOIL MOISTURE THRESHOLD FOR CCCMABF=.FALSE.
        LOGICAL         :: CCCMABF = .TRUE. !< Use CCCma bare soil fraction or not
!
!>      SOIL TYPE DATA
!>
!>      SOLSPE --> SOIL CARACTERISTICS:\n
!>      ZOBLER texture classes\n
!>      SOLSPE: for 4 populations : values = 3*(Dmed sig p);\n
!>                                         ratio of fluxes;\n
!>                                         residual moisture\n
!>      \n
!>      Populations: Coarse sand, medium/fine sand, Silt, Clay\n
!>      \n
!>      soil type 1 : Coarse\n
!>      soil type 2 : Medium\n
!>      soil type 3 : Fine\n
!>      soil type 4 : Coarse Medium\n
!>      soil type 5 : Coarse Fine\n
!>      soil type 6 : Medium Fine\n
!>      soil type 7 : Coarse_dp, Medium_dp, Fine\n
!>      soil type 8 : Organic\n
!>      soil type 9 : Ice\n
!>      soil type 10 : Potential Lakes (additional)\n
!>      soil type 11 : Potential Lakes (clay)\n
!>      soil type 12 : Potential Lakes Australia\n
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
