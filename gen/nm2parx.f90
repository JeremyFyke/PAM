!>\file 
!>\brief Transformation of number and mass to PLA parameters, including
!>       calculation of aerosol density for internally mixed aerosol and
!>       mass and number corrections, if necessary.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0, &
                          PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN, &
                          PINUM,PIMAS,PIFRC, &
                          CNR,CMR,RSN1,RSM1,VRN1,VRM1, &
                          RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 04/2015 - K.VONSALZEN   COSMETIC CHANGE FOR GCM18:
!     *                             PENUM,PEMAS AND PINUM,PIMAS DECLARED
!     *                             WITH INTENT(INOUT) INSTEAD OF INTENT(IN).
!     * MAY 26/2010 - K.VONSALZEN   CHANGE ARGUMENT LIST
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
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: CNR !< Corrected number 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: CMR !< Corrected mass
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RSN1 !< PLA numerical diagnostic array (number residuum 1)
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RSM1 !< PLA numerical diagnostic array (mass residuum 1)
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RSN2 !< PLA numerical diagnostic array (number residuum 2)
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: RSM2 !< PLA numerical diagnostic array (mass residuum 2) 
      REAL, INTENT(INOUT), DIMENSION(ILGA) :: VRN1 !< PLA numerical diagnostic array (vertically integrated number residuum 1) 
      REAL, INTENT(INOUT), DIMENSION(ILGA) :: VRM1 !< PLA numerical diagnostic array (vertically integrated mass residuum 1)
      REAL, INTENT(INOUT), DIMENSION(ILGA) :: VRN2 !< PLA numerical diagnostic array (vertically integrated number residuum 2)
      REAL, INTENT(INOUT), DIMENSION(ILGA) :: VRM2 !< PLA numerical diagnostic array (vertically integrated mass residuum 2)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VITRM !< Pressure in \f$kg/m^2\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of 
                                                               !<the size sections for externally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDPHI0 !< Dry particle radius in the centres of the size
                                                               !< sections for externally mixed aerosol \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDDN !< Density of dry aerosol particle \f$[kg/m^3]\f$, external mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed aerosol \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of 
                                                               !< the size sections for internally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIDPHI0 !< Dry particle radius in the centres of the size
                                                               !< sections for internally mixed aerosol \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed aerosol \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PIDDN !< Density of dry aerosol particle \f$[kg/m^3]\f$, internal mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol species mass fraction
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA) :: CORN,CORM,RESN,RESM,CORNT,CORMT, &
                                    RESNT,RESMT
      LOGICAL :: KARGS1,KARGS2
      INTEGER :: L
!
!-----------------------------------------------------------------------
!     * UPDATE DRY PARTICLE DENSITY (INTERNALLY MIXED AEROSOL).
!
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDN,PIFRC,ILGA,LEVA)
!
!-----------------------------------------------------------------------
!     * INITIALIZATIONS.
!
      KARGS1=.TRUE.
      KARGS2=.TRUE.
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
!     * DIAGNOSE NUMBER AND MASS CORRECTION TERMS.
!
      IF ( KARGS1 ) THEN
        CNR=CNR+CORN
        CMR=CMR+CORM
        RSN1=RSN1+RESN
        RSM1=RSM1+RESM
        DO L=1,LEVA
          VRN1(:)=VRN1(:)+VITRM(:,L)*RESN(:,L)
          VRM1(:)=VRM1(:)+VITRM(:,L)*RESM(:,L)
        ENDDO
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
!     * DIAGNOSE NUMBER AND MASS CORRECTION TERMS.
!
      IF ( KARGS2 ) THEN
        RSN2=RSN2+RESN
        RSM2=RSM2+RESM
        DO L=1,LEVA
          VRN2(:)=VRN2(:)+VITRM(:,L)*RESN(:,L)
          VRM2(:)=VRM2(:)+VITRM(:,L)*RESM(:,L)
        ENDDO
      ENDIF
!
      END SUBROUTINE NM2PARX
