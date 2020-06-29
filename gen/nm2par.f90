!>\file 
!>\brief Transformation of number and mass to PLA parameters, including
!>       calculation of aerosol density for internally mixed aerosol and
!>       mass and number corrections, if necessary.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0, &
                         PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN, &
                         PINUM,PIMAS,PIFRC,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 04/2015 - K.VONSALZEN   COSMETIC CHANGE FOR GCM18:
!     *                             PENUM,PEMAS AND PINUM,PIMAS DECLARED
!     *                             WITH INTENT(INOUT) INSTEAD OF INTENT(IN).
!     * MAY 26/2010 - K.VONSALZEN   ADD ILGA,LEVA, REMOVE PSIZES
!     * JAN 12/2009 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIDDN !< (Dry) density for internally mixed aerosol particles
                                                             !< \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                             !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIN0  !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
                                                             !< amplitude) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed
                                                             !< aerosol \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHI0!< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
                                                             !< width), int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
                                                             !< mode size) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type
                                                                  !< for internally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIDPHI0 !< Section size parameter for internally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIPHIS0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of
                                                                !< the size sections for internally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDDN !< (Dry) density for externally mixed aerosol particles 
                                                             !< \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed
                                                             !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0  !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, 
                                                             !< amplitude) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed
                                                             !< aerosol \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0!< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
                                                             !< width), ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, 
                                                             !< mode size) ext. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEDPHI0 !< Section size parameter for externally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHIS0 !< Dry particle size (\f$ln(R_p /R_0)\f$) at the boundaries of 
                                                                !< the size sections for externally mixed aerosol
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA) :: CORN,CORM,RESN,RESM,CORNT,CORMT,RESNT,RESMT
!
!-----------------------------------------------------------------------
!     * UPDATE DRY PARTICLE DENSITY (INTERNALLY MIXED AEROSOL).
!
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDN,PIFRC,ILGA,LEVA)
!
!-----------------------------------------------------------------------
!     * INITIALIZATIONS.
!
      CORN=0.
      CORM=0.
      RESN=0.
      RESM=0.
!
!-----------------------------------------------------------------------
!     * AEROSOL NUMBER AND MASS ADJUSTMENTS.
!
      IF ( ISAEXT > 0 ) THEN
        CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PENUM,PEMAS,PEDDN, &
                    PEISMIN,PEISMAX,PEPHISS,PEDPHIS,ILGA,LEVA,ISAEXT)
        CORN=CORN+CORNT
        CORM=CORM+CORMT
        RESN=RESN+RESNT
        RESM=RESM+RESMT
      ENDIF
      IF ( ISAINT > 0 ) THEN
        CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PINUM,PIMAS,PIDDN, &
                    PIISMIN,PIISMAX,PIPHISS,PIDPHIS,ILGA,LEVA,ISAINT)
        CORN=CORN+CORNT
        CORM=CORM+CORMT
        RESN=RESN+RESNT
        RESM=RESM+RESMT
      ENDIF
!
!     * UPDATE BASIC PLA PARAMETERS.
!
      IF ( ISAEXT > 0 ) THEN
        CALL NM2PLA(PEN0,PEPHI0,PEPSI,RESN,RESM,PENUM,PEMAS, &
                    PEDDN,PEPHISS,PEDPHIS,PEPHIS0,PEDPHI0, &
                    ILGA,LEVA,ISAEXT,KPEXT)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        CALL NM2PLA(PIN0,PIPHI0,PIPSI,RESN,RESM,PINUM,PIMAS, &
                    PIDDN,PIPHISS,PIDPHIS,PIPHIS0,PIDPHI0, &
                    ILGA,LEVA,ISAINT,KPINT)
      ENDIF
!
      END SUBROUTINE NM2PAR
