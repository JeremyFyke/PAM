!>    \file 
!>
!>    \brief Purpose: Particle growth for particle number.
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
! 
      SUBROUTINE PGRWTH0 (TNUM,RESN,I0L,I0R,DP0L,DP0R,DP0S, &
                          PN0,ILGA,LEVA,ISEC)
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
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: TNUM !< Number size distribution from N(PHI(T))=N(PHI(T=0))
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RESN !< Number residuum from numerical truncation in growth
!                                                       !< calculations (KG/KG), ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$)
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0L !< Particle diameter
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0R !< Particle diameter
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DP0S !< Particle diameter
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of size sections for each type of aerosol
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0L !< Left-hand side part of the modified section
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: I0R !< Right-hand side part of the modified section
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IL, IS, ISI, L
!
!-----------------------------------------------------------------------
!     * INITIALIZATION.
!
      TNUM=0.
!
!-----------------------------------------------------------------------
!>    Calculate number and mass in each section.
!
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
!>         Number size distribution from N(PHI(T))=N(PHI(T=0))
!
           TNUM(IL,L,IS)=TNUM(IL,L,IS)+PN0(IL,L,ISI)*DP0L(IL,L,ISI)
         ENDIF
!
!>        Calculate contribution in each section from the right-hand
!>        side part of the modified section.
!
         IS=I0R(IL,L,ISI)
         IF ( IS >= 1 .AND. IS <= ISEC .AND. PN0(IL,L,ISI) > YTINY &
             .AND. I0L(IL,L,ISI) /= IS                          )  THEN
!
!>         Number size distribution from N(PHI(T))=N(PHI(T=0))
!
           TNUM(IL,L,IS)=TNUM(IL,L,IS)+PN0(IL,L,ISI)*DP0R(IL,L,ISI)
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
!>       Number size distribution from N(PHI(T))=N(PHI(T=0))
!
           RESN(IL,L)=RESN(IL,L)+PN0(IL,L,ISI)*DP0S(IL,L,ISI)
         ENDIF
      ENDDO
      ENDDO
      ENDDO
!
      END SUBROUTINE PGRWTH0
