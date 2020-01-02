      MODULE TRC2NM_MOD
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
!     TRACER ARRAYS IN THE GCM. CALCULATE TOTAL MASS AND MASS FRACTIONS 
!     FOR INTERNALLY MIXED TYPES OF AEROSOL.  UPDATE DENSITY (INTERNAL 
!     MIXTURE) AND PLA PARAMETERS.
!
!     HISTORY:
!     --------
!     * DEC 02/2019 - S. HANNA  CONSOLIDATED CODE FROM SUBROUTINES PAM 
!                               AND PAMD
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      IMPLICIT NONE
!
      CONTAINS
        SUBROUTINE TRC2NM (TRAC,PENUM,PEMAS,PINUM,PIMAS,PIFRC,ILGA,LEVA, &
                           PEN0,PEPHI0,PEPSI,PIN0,PIPHI0,PIPSI,PIDDN, &
                           PEDDN,PEPHIS0,PEDPHI0,PIPHIS0,PIDPHI0, &
                           KXTRA2, &
                           CORN,CORM,RSN1,RSM1,VRN1,VRM1, &
                           RSN2,RSM2,VRN2,VRM2,VITRM)
!
!-----------------------------------------------------------------------
!
!     * EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
!     * TRACER ARRAYS IN THE GCM.
!
!
        INTEGER, INTENT(IN) :: ILGA,LEVA
        REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM,PEMAS
        REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM,PIMAS
        REAL, INTENT(IN), DIMENSION(ILGA,LEVA,NTRACT) :: TRAC
        REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC
        REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0,PEPHI0,PEPSI
        REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIN0,PIPHI0,PIPSI,PIDDN
        REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDDN,PEPHIS0,PEDPHI0
        REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHIS0,PIDPHI0
        LOGICAL, OPTIONAL, INTENT(IN) :: KXTRA2
        REAL, OPTIONAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: CORN,CORM,RSN1,RSM1,RSN2,RSM2
        REAL, OPTIONAL, INTENT(INOUT), DIMENSION(ILGA) :: VRN1,VRM1,VRN2,VRM2
        REAL, OPTIONAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VITRM
        INTEGER :: KX, IMLIN, IL, L, IS, IST
        REAL :: XRTMP
!      
        IF ( ISAEXT > 0 ) THEN
          PENUM=TRAC(:,:,INSEX:INFEX)
          PEMAS=TRAC(:,:,IMSEX:IMFEX)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          PINUM=TRAC(:,:,INSIN:INFIN)
        ENDIF
!
!-----------------------------------------------------------------------
!     * TOTAL MASS AND MASS FRACTIONS FOR INTERNALLY MIXED TYPES
!     * OF AEROSOL.
!
!
        IF ( ISAINT > 0 ) PIMAS=0.
        DO IS=1,ISAINT
        DO IST=1,SINTF%ISAER(IS)%ITYPT
          IMLIN=SINTF%ISAER(IS)%ISM(IST)
          PIMAS(:,:,IS)=PIMAS(:,:,IS)+TRAC(:,:,IMLIN)
        ENDDO
        ENDDO
        DO IS=1,ISAINT
        DO IST=1,SINTF%ISAER(IS)%ITYPT
          KX=SINTF%ISAER(IS)%ITYP(IST)
          IMLIN=SINTF%ISAER(IS)%ISM(IST)
          DO L=1,LEVA
          DO IL=1,ILGA
            XRTMP=TRAC(IL,L,IMLIN)
            IF ( 2+ABS(EXPONENT(XRTMP) - EXPONENT(PIMAS(IL,L,IS))) &
                < MAXEXPONENT(XRTMP) .AND. PIMAS(IL,L,IS)/=0. ) THEN
              IF ( XRTMP > YTINY ) THEN
                PIFRC(IL,L,IS,KX)=MIN(MAX(XRTMP/PIMAS(IL,L,IS),0.),1.)
              ELSE
                PIFRC(IL,L,IS,KX)=0.
              ENDIF
            ELSE
              PIFRC(IL,L,IS,KX)=1./REAL(SINTF%ISAER(IS)%ITYPT)
            ENDIF
          ENDDO
          ENDDO
        ENDDO
        ENDDO
!
!-----------------------------------------------------------------------
!     * UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
!
!
        IF ( PRESENT(KXTRA2) ) THEN
          IF (KXTRA2) THEN
            CALL NM2PARX (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0, &
                          PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN, &
                          PINUM,PIMAS,PIFRC, &
                          CORN,CORM,RSN1,RSM1,VRN1,VRM1, &
                          RSN2,RSM2,VRN2,VRM2,VITRM,ILGA,LEVA)
          ELSE
            CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0, &
                         PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN, &
                         PINUM,PIMAS,PIFRC,ILGA,LEVA)
          ENDIF
        ELSE
          CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0, &
                       PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN, &
                       PINUM,PIMAS,PIFRC,ILGA,LEVA)
        ENDIF
        END SUBROUTINE TRC2NM
!
      END MODULE TRC2NM_MOD
