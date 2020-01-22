!>    \file 
!>
!>    \brief Purpose: Particle growth from condensation of aerosol mass with an
!>                    associated change in particle radius R -> R+C/R. 
!>
!>    \note 
!>    It is assumed that sections initially have the same size and that
!>    growth leads to a an equal or smaller width of each section.
!>    The subroutine treats growth in particle size space based on
!>    a Lagrangian approach.
!> 
!>    \author 
!>    K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE PGRWTHS (TMAS,RESM,FRC,I0L,I0R, &
                          DP0L,DP1L,DP2L,DP3L,DM1L,DM2L,DM3L, &
                          DP0R,DP1R,DP2R,DP3R,DM1R,DM2R,DM3R, &
                          DP0S,DP1S,DP2S,DP3S,DM1S,DM2S,DM3S, &
                          CGR1,CGR2,PN0,DRYDN,ILGA,LEVA,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 19/2010 - K.VONSALZEN   CORRECT USE OF MASS FRACTION
!     * FEB 20/2005 - K.VONSALZEN   NEW.
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE FPDEF
!
      IMPLICIT NONE 
!
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: TMAS !< Mass size distribution 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RESM !<Mass residuum from numerical truncation in growth calculations
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: CGR1 !< Growth rate
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: CGR2 !< Growth rate
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: FRC !< Fraction  
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0L 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP1L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP2L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM1L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM2L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM3L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP1R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP2R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM1R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM2R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM3R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP1S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP2S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM1S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM2S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DM3S
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers 
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L !< Left-hand side part of the modified section
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0R !< Right-hand side part of the modified section
!
!    INTERNAL WORK VARIABLES
!
      REAL(R8) :: C0,C1,C2,TP0L,TP1L,TP2L,TP3L,TP0R,TP1R,TP2R,TP3R, &
                  TP0S,TP1S,TP2S,TP3S,TM1L,TM2L,TM3L,TM1R,TM2R,TM3R, &
                  TM1S,TM2S,TM3S
      INTEGER :: IL, IS, ISI, L
      REAL :: ATMP, CT
!
!-----------------------------------------------------------------------
!     * INITIALIZATION.
!
      TMAS=0.
!
!-----------------------------------------------------------------------
!>    Calculate number and mass in each section.
!
      DO ISI=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
!
!>     Calculate contribution in each section from the left-hand
!>     side part of the modified section.
!
         IS=I0L(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY &
                                                                )  THEN
!
!>       Mass size distribution from
!>       M(PHI(T))=F*(R(T=0)+C/R(T=0))**3*N(PHI(T=0))
!
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP0L=DP0L(IL,L,ISI)
           TP1L=DP1L(IL,L,ISI)
           TP2L=DP2L(IL,L,ISI)
           TP3L=DP3L(IL,L,ISI)
           TM1L=DM1L(IL,L,ISI)
           TM2L=DM2L(IL,L,ISI)
           TM3L=DM3L(IL,L,ISI)
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3L &
                                    +CT*(3._R8*TP2L*C2+3._R8*TP1L*(C1 &
                                    +C2**2)+TP0L*C2*(6._R8*C1+C2**2) &
                                    +3._R8*TM1L*C1*(C1+C2**2) &
                                    +3._R8*TM2L*(C1**2*C2)+TM3L*C1**3)
         ENDIF
!
!>       Calculate contribution in each section from the right-hand
!>       side part of the modified section.
!
         IS=I0R(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY &
             .AND. I0L(IL,L,ISI) /= IS                          )  THEN
!
!>       Mass size distribution from
!>       M(PHI(T))=F*(R(T=0)+C/R(T=0))**3*N(PHI(T=0))
!
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP0R=DP0R(IL,L,ISI)
           TP1R=DP1R(IL,L,ISI)
           TP2R=DP2R(IL,L,ISI)
           TP3R=DP3R(IL,L,ISI)
           TM1R=DM1R(IL,L,ISI)
           TM2R=DM2R(IL,L,ISI)
           TM3R=DM3R(IL,L,ISI)
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3R &
                                    +CT*(3._R8*TP2R*C2+3._R8*TP1R*(C1 &
                                    +C2**2)+TP0R*C2*(6._R8*C1+C2**2) &
                                    +3._R8*TM1R*C1*(C1+C2**2) &
                                    +3._R8*TM2R*(C1**2*C2)+TM3R*C1**3)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
!
!-----------------------------------------------------------------------
!>    Residuum due to particles growing to sizes larger than
!>    the spectrum cutoff.
!
      DO ISI=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
         IF ( (I0R(IL,L,ISI) == (ISEC+1) .OR. I0L(IL,L,ISI) == 0) &
            .AND. PN0(IL,L,ISI) > YTINY ) THEN
!
!>       Mass size distribution from
!>       M(PHI(T))=F*(R(T=0)+C/R(T=0))**3*N(PHI(T=0))
!
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP0S=DP0S(IL,L,ISI)
           TP1S=DP1S(IL,L,ISI)
           TP2S=DP2S(IL,L,ISI)
           TP3S=DP3S(IL,L,ISI)
           TM1S=DM1S(IL,L,ISI)
           TM2S=DM2S(IL,L,ISI)
           TM3S=DM3S(IL,L,ISI)
           RESM(IL,L)=RESM(IL,L)+C0*TP3S &
                                    +CT*(3._R8*TP2S*C2+3._R8*TP1S*(C1 &
                                    +C2**2)+TP0S*C2*(6._R8*C1+C2**2) &
                                    +3._R8*TM1S*C1*(C1+C2**2) &
                                    +3._R8*TM2S*(C1**2*C2)+TM3S*C1**3)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
!
      END SUBROUTINE PGRWTHS
