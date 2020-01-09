!>    \file
!>    \brief Calculates sea salt concentrations in the first model layer
!>
!>    @authors M. Lazare, K. von Salzen, and X.Y. Ma
!
      SUBROUTINE SSFCC (PN0,PHI0,PSI,ZSPD,FWAT,ILGA,ISEC)
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     CALCULATION OF SEA SALT CONCENTRATIONS IN FIRST MODEL LAYER
!
!     HISTORY:
!     --------
!     * FEB 05/2015 - M.LAZARE/     NEW VERSION FOR GCM18:
!     *               K.VONSALZEN.  - FWAT PASSED IN INSTEAD OF {GC,MASK},
!     *                             - CHANGE TO "PHI0" VALUE.
!     *                             - TUNESS INCREASED FROM 6 TO 12.
!     * NOV 14/2013 - M.LAZARE.     TUNESS CHANGED TO VALUE OF 6.
!     * JUN 14/2007 - K.VONSALZEN   REVISED FOR NEW PLA FRAMEWORK.
!     * APR 19/2005 - X.Y. MA       NEW
!
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE 
!
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ZSPD !< Surface wind speed \f$[m/sec]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA) :: FWAT !< Fraction water 
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PN0 !< First PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) 
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PHI0 !< Second PLA size distribution parameter (\f$\phi_{0,i}\f$, width)
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PSI !< Third PLA size distribution parameter (\f$\psi_{i}\f$, mode size)
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: ISEC !< Number of size sections 
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IL
!
!==================================================================
!     PHYSICAL (ADJUSTABLE) PARAMETERS
!
      REAL, PARAMETER :: TUNESS=12. !< This is the adjustable parameter for computing sea salt  
                                    !! concentration in the first model layer
                                    !! Its minimum/default/maximum is (?/12/?).
!
!==================================================================
!
!     * INITIALIZATION OF PLA PARAMETERS.
!
      PN0 =0.
      PHI0=YNA
      PSI =YNA
!
!     * WIND-SPEED DEPENDENT PLA PARAMETERS BASED ON PARAMETERIZATION
!     * BY LEWIS AND SCHWARTZ. A GROWTH FACTOR OF 2.1859 IS ASSUMED
!     * TO CONVERT THE PARTICLE SIZE AT 80% TO 0% RELATIVE HUMIDITY.
!
      !> <b>Details about the wind-speed dependent calculation of PLA parameters</b>\n
      !> Based on the parameterization by Lewis and Schwartz.\n
      !> A growth factor of 2.1859 is assumed to convert the particle size 
      !> at 80% to 0% relative humidity.
!
      DO IL=1,ILGA
        IF (FWAT(IL).GT.0.) THEN
          PN0 (IL,:)=TUNESS*30400.*ZSPD(IL)**2
!          PHI0(IL,:)=-0.3085E+01
          PHI0(IL,:)=-0.2679E+01
!          PHI0(IL,:)=-0.2391E+01
!          PHI0(IL,:)=-0.1986E+01
          PSI (IL,:)=0.4716E+00
        ENDIF
      ENDDO
!
      END SUBROUTINE SSFCC
