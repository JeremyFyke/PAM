!>    \file
!> 
!>    \brief Purpose: Particle growth from condensation of aerosol mass for passive
!>    aerosol species without change in species mass. 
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
      SUBROUTINE PGRWTHN (TMAS,RESM,FRC,I0L,I0R,DP3L,DP3R, &
                          DP3S,PN0,DRYDN,ILGA,LEVA,ITRS,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 20/2005 - K.VONSALZEN   NEW.
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE FPDEF
!
      IMPLICIT NONE 
!
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC,ITRS) :: TMAS !< Mass size distributionMass size distribution
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ITRS) :: RESM !< Mass residuum from numerical truncation in growth calculations
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC,ITRS) :: FRC !< Fraction
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3L
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3R
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP3S
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L !< Left-hand side part of the modified section
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0R !< Right-hand side part of the modified section
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IL, IS, ISI, IT, ITRS, L
      REAL :: C0
!-----------------------------------------------------------------------
!     * INITIALIZATION.
!
      TMAS=0.
!
!-----------------------------------------------------------------------
!>    Calculate number and mass in each section.
!
      DO IT=1,ITRS
        DO ISI=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
!
!>       Calculate contribution in each section from the left-hand
!>       side part of the modified section.
!
           IS=I0L(IL,L,ISI)
           IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY &
                                                                )  THEN
!
!>         Mass size distribution from
!>         M(PHI(T))=F*(R(T=0))**3*N(PHI(T=0))
!
             C0=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*FRC(IL,L,ISI,IT)*YCNST
             TMAS(IL,L,IS,IT)=TMAS(IL,L,IS,IT)+C0*DP3L(IL,L,ISI)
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
!>         M(PHI(T))=F*(R(T=0))**3*N(PHI(T=0))
!
             C0=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*FRC(IL,L,ISI,IT)*YCNST
             TMAS(IL,L,IS,IT)=TMAS(IL,L,IS,IT)+C0*DP3R(IL,L,ISI)
           ENDIF
        ENDDO
        ENDDO
        ENDDO
!
!-----------------------------------------------------------------------
!>      Residuum due to particles growing to sizes larger than
!>      the spectrum cutoff.
!
        DO ISI=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
           IF ( (I0R(IL,L,ISI) == (ISEC+1) .OR. I0L(IL,L,ISI) == 0) &
               .AND. PN0(IL,L,ISI) > YTINY ) THEN
!
!>         Mass size distribution from
!>         M(PHI(T))=F*(R(T=0))**3*N(PHI(T=0))
!
             C0=PN0(IL,L,ISI)*DRYDN(IL,L,ISI)*FRC(IL,L,ISI,IT)*YCNST
             RESM(IL,L,IT)=RESM(IL,L,IT)+C0*DP3S(IL,L,ISI)
           ENDIF
        ENDDO
        ENDDO
        ENDDO
      ENDDO
!
      END SUBROUTINE PGRWTHN
