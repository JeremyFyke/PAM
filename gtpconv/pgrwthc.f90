!>    \file
!>
!>    \brief Purpose: Particle growth from in-situ chemical production of aerosol mass
!>                    with an associated change in particle radius R -> C*R.
!>
!>    \note
!>    It is assumed that sections initially have the same size and that
!>    growth leads to a an equal or smaller width of each section.
!>    the subroutine treats growth in particle size space based on
!>    a Lagrangian approach.
!>
!>    \author
!>    K. von Salzen
!>
!-----------------------------------------------------------------------
      SUBROUTINE PGRWTHC (TMAS,RESM,FRC,I0L,I0R, &
                          DP3L,DP4L,DP5L,DP6L,DP3R,DP4R,DP5R, &
                          DP6R,DP3S,DP4S,DP5S,DP6S, &
                          CGR1,CGR2,PN0,DRYDN,ILGA,LEVA,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * SEP 27/2007 - K.VONSALZEN   NEW.
!-----------------------------------------------------------------------
!
      USE SDPARM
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
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3L 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP4L 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP5L 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP6L 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3R 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP4R 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP5R 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP6R 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3S 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP4S
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP5S 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP6S 
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L !< Left-hand side part of the modified section
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0R !< Right-hand side part of the modified section
!
!     INTERNAL WORK VARIABLES
!
      REAL(R8) :: C0,C1,C2,TP3L,TP4L,TP5L,TP6L,TP3R,TP4R,TP5R,TP6R, &
                  TP3S,TP4S,TP5S,TP6S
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
!>      Calculate contribution in each section from the left-hand
!>      side part of the modified section.
!
         IS=I0L(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY &
                                                                )  THEN
!
!>        Mass size distribution from
!>        M(PHI(T))=F*(C*R(T=0))**3*N(PHI(T=0))
!
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP3L=DP3L(IL,L,ISI)
           TP4L=DP4L(IL,L,ISI)
           TP5L=DP5L(IL,L,ISI)
           TP6L=DP6L(IL,L,ISI)
           IF ( ABS(C2) > YTINY ) THEN
             ATMP=3._R8*TP4L*C2*C1**2+3._R8*TP5L*C1*C2**2+TP6L*C2**3
           ELSE
             ATMP=0.
           ENDIF
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3L+CT*(TP3L*(C1**3-1.) &
                                                                +ATMP)
         ENDIF
!
!>       Calculate contribution in each section from the right-hand
!>       side part of the modified section.
!
         IS=I0R(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY &
             .AND. I0L(IL,L,ISI) /= IS                          )  THEN
!
!>         Mass size distribution from
!>         M(PHI(T))=F*(C*R(T=0))**3*N(PHI(T=0))
!
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP3R=DP3R(IL,L,ISI)
           TP4R=DP4R(IL,L,ISI)
           TP5R=DP5R(IL,L,ISI)
           TP6R=DP6R(IL,L,ISI)
           IF ( ABS(C2) > YTINY ) THEN
             ATMP=3._R8*TP4R*C2*C1**2+3._R8*TP5R*C1*C2**2+TP6R*C2**3
           ELSE
             ATMP=0.
           ENDIF
           TMAS(IL,L,IS)=TMAS(IL,L,IS)+C0*TP3R+CT*(TP3R*(C1**3-1.) &
                                                                +ATMP)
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
!>       M(PHI(T))=F*(C*R(T=0))**3*N(PHI(T=0))
!
           CT=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*YCNST
           C0=CT*FRC(IL,L,ISI)
           C1=CGR1(IL,L,ISI)
           C2=CGR2(IL,L,ISI)
           TP3S=DP3S(IL,L,ISI)
           TP4S=DP4S(IL,L,ISI)
           TP5S=DP5S(IL,L,ISI)
           TP6S=DP6S(IL,L,ISI)
           IF ( ABS(C2) > YTINY ) THEN
             ATMP=3._R8*TP4S*C2*C1**2+3._R8*TP5S*C1*C2**2+TP6S*C2**3
           ELSE
             ATMP=0.
           ENDIF
           RESM(IL,L)=RESM(IL,L)+C0*TP3S+CT*(TP3S*(C1**3-1.)+ATMP)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
!
      END SUBROUTINE PGRWTHC
