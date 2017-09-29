      SUBROUTINE SDCOPYE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI, &
                         INDH,INDV,NSAMPL,NS0,ILGA,LEVA)
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     COPY SIZE DISTRIBUTION INFORMATION FROM INPUT INTO CORRESPONDING
!     PLA ARRAYS.
!
!     HISTORY:
!     --------
!     * APR 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDI
      USE SDPARM
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM,PEMAS, &
                                                     PEN0,PEPHI0,PEPSI
      INTEGER, INTENT(IN), DIMENSION(NS0:NSAMPL) :: INDH,INDV
!
!-----------------------------------------------------------------------
!     * COPY RESULTS FOR EXTERNALLY MIXED AEROSOL INTO CORRESPONDING
!     * PLA ARRAYS.
!
      IF ( ISAEXT > 0 ) THEN
        PEN0  =YNA
        PEPHI0=YNA
        PEPSI =YNA
        PENUM =YNA
        PEMAS =YNA
      ENDIF
      DO NX=NS0,NSAMPL
        IL=INDH(NX)
        L =INDV(NX)
        IF ( L /= INA ) THEN
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PEN0  (IL,L,ISI)=CEXT(NX)%TP(KX)%PN0  (IS)
                PEPHI0(IL,L,ISI)=CEXT(NX)%TP(KX)%PPHI0(IS)
                PEPSI (IL,L,ISI)=CEXT(NX)%TP(KX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PENUM(IL,L,ISI)=CEXT(NX)%TP(KX)%NUM(IS)
                PEMAS(IL,L,ISI)=CEXT(NX)%TP(KX)%MAS(IS)
              ENDDO
            ENDIF
          ENDIF
        ELSE
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PEN0  (IL,:,ISI)=CEXT(NX)%TP(KX)%PN0  (IS)
                PEPHI0(IL,:,ISI)=CEXT(NX)%TP(KX)%PPHI0(IS)
                PEPSI (IL,:,ISI)=CEXT(NX)%TP(KX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PENUM(IL,:,ISI)=CEXT(NX)%TP(KX)%NUM(IS)
                PEMAS(IL,:,ISI)=CEXT(NX)%TP(KX)%MAS(IS)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
      END SUBROUTINE SDCOPYE
