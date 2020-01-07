      SUBROUTINE TRC2NM (TRAC,PENUM,PEMAS,PINUM,PIMAS,PIFRC,ILGA,LEVA) 
!
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
!     TRACER ARRAYS IN THE GCM. CALCULATE TOTAL MASS AND MASS FRACTIONS 
!     FOR INTERNALLY MIXED TYPES OF AEROSOL.   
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
      INTEGER, INTENT(IN) :: ILGA,LEVA
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM,PEMAS
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM,PIMAS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,NTRACT) :: TRAC
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC
      INTEGER :: KX, IMLIN, IL, L, IS, IST
      REAL :: XRTMP
!      
!-----------------------------------------------------------------------
!
!     * EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
!     * TRACER ARRAYS IN THE GCM.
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
      END SUBROUTINE TRC2NM
