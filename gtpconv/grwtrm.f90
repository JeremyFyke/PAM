!>    \file
!>    \brief Rate coefficient for condensation of H2SO4 onto pre-existing aerosol
!>
!>    @author K. von Salzen
!
      SUBROUTINE GRWTRM(CNDGP,CGR1,CGR2,CT1,CT2,PN0,ANUM,WETRC, &
                        DRYRC,DRYR,DDN,PHI0,PSI,PHISS,DPHIS, &
                        FRP,DFSO4,WRAT,RHOA,LEVA,ILGA,ISEC)
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     RATE COEFFICIENT FOR CONDENSATION OF H2SO4 ONTO PRE-EXISTING
!     AEROSOL (CNDGP, IN 1/S).
!
!     HISTORY:
!     --------
!     * APR 17/2015 - K.VONSALZEN   CHANGES TO SUPPORT SINGLE PRECISION
!     * NOV 17/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDCODE
      USE FPDEF
!
      IMPLICIT NONE
!
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CNDGP !< Rate coefficient for 
                                                                !< condensation of H2SO4 onto
                                                                !< pre-existing aerosol \f$[1/sec]\f$
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CT1 !< Term for calculation of section-mean 
                                                              !< condensation rate. 
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CT2 !< Term for calculation of section-mean
                                                              !< condensation rate.
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CGR1 !< Term for calculation of growth factor 
                                                           !< (CG, m5/kg/sec)
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CGR2 !< Term for calculation of growth factor
                                                           !< (CG, m5/kg/sec)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: ANUM 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DDN
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHISS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHIS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: DFSO4
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: FRP
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA
      REAL, INTENT(IN), DIMENSION(ISEC) :: DRYRC
      REAL, INTENT(IN), DIMENSION(ISEC+1) :: DRYR
      REAL, INTENT(IN) :: WRAT
      REAL(R8), DIMENSION(ILGA,LEVA,ISEC) :: DBL
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IL, IS, ISEC, L
      REAL :: AFL, RMOM1, RMOM2
      REAL(R8) :: FGR,WETRL,WETRR,AKNL,AKNR,FNL,FNR,ANL,ANR,DR,DAFDR, &
                  CTERM
!
!     * INTRINSIC FUNCTIONS.
!
      REAL(R8) :: ZFN,ZAN,AG1,AG2
      ZFN(AG1)=(1.+AG1)/(1.+1.71*AG1+1.33*AG1*AG1)
      ZAN(AG1,AG2)=1./(1.+1.33*AG1*AG2*(1./ACE-1.))
!
!-----------------------------------------------------------------------
!
      CGR1=0.
      CGR2=0.
      CT1=0.
      CT2=0.
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY ) THEN
          FGR=WETRC(IL,L,IS)/DRYRC(IS)
!
!         * TERM A*F IN GROWTH EQUATION AT LOWER AND UPPER BOUNDARIES
!         * OF THE SECTION FROM LINEARIZATION.
!
          WETRL=FGR*DRYR(IS)
          AKNL=FRP(IL,L)/WETRL
          FNL=ZFN(AKNL)
          ANL=ZAN(AKNL,FNL)
          WETRR=FGR*DRYR(IS+1)
          AKNR=FRP(IL,L)/WETRR
          FNR=ZFN(AKNR)
          ANR=ZAN(AKNR,FNR)
          AFL=FNL*ANL
          DR=DRYR(IS+1)-DRYR(IS)
          DAFDR=(FNR*ANR-AFL)/DR
!
!         * TERMS FOR CALCULATION OF SECTION-MEAN CONDENSATION RATE.
!
          CTERM=4.*YPI*DFSO4(IL,L)*FGR*RHOA(IL,L)
          CT1(IL,L,IS)=CTERM*(AFL-DAFDR*DRYR(IS))
          CT2(IL,L,IS)=CTERM*DAFDR
!
!         * TERMS FOR CALCULATION OF GROWTH FACTOR (CG, M5/KG/SEC).
!
          CTERM=DFSO4(IL,L)*FGR*WRAT/DDN(IL,L,IS)
          CGR1(IL,L,IS)=CTERM*(AFL-DAFDR*DRYR(IS))
          CGR2(IL,L,IS)=CTERM*DAFDR
        ENDIF
      ENDDO
      ENDDO
      ENDDO
      RMOM1=1.
      RMOM2=2.
      DBL=PN0
      CNDGP=DBL*(CT1*SDINT(PHI0,PSI,RMOM1,PHISS,DPHIS,ILGA,LEVA,ISEC) &
                +CT2*SDINT(PHI0,PSI,RMOM2,PHISS,DPHIS,ILGA,LEVA,ISEC))
      CNDGP=MAX(0._R8,CNDGP)
!
      END SUBROUTINE GRWTRM
!
!>    \file
!>    Rate coefficient for condensation of H2SO4 onto pre-existing aerosol
!>    (CNDGP, in 1/sec) 
