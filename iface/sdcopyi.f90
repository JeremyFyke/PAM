      SUBROUTINE SDCOPYI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIFRC, &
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
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM,PIMAS, &
                                                     PIN0,PIPHI0,PIPSI
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC
      INTEGER, INTENT(IN), DIMENSION(NS0:NSAMPL) :: INDH,INDV
      REAL, ALLOCATABLE, DIMENSION(:) :: FRC
!
!-----------------------------------------------------------------------
!     * INITIALIZE WORK AND IO ARRAYS AND ALLOCATE MEMORY.
!
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(FRC(AINTF%ISEC))
        PIFRC=0.
      ENDIF
!
!-----------------------------------------------------------------------
!     * COPY RESULTS FOR EXTERNALLY MIXED AEROSOL INTO CORRESPONDING
!     * PLA ARRAYS.
!
      IF ( ISAINT > 0 ) THEN
        PIN0  =YNA
        PIPHI0=YNA
        PIPSI =YNA
        PINUM =YNA
        PIMAS =YNA
      ENDIF
      DO NX=NS0,NSAMPL
        IL=INDH(NX)
        L =INDV(NX)
        IF ( L /= INA ) THEN
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PIN0  (IL,L,ISI)=CINT(NX)%PN0  (IS)
                PIPHI0(IL,L,ISI)=CINT(NX)%PPHI0(IS)
                PIPSI (IL,L,ISI)=CINT(NX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PINUM(IL,L,ISI)=CINT(NX)%NUM(IS)
              ENDDO
              PIMAS(IL,L,:)=0.
              DO KX=1,KINT
              DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
                PIMAS(IL,L,IS)=PIMAS(IL,L,IS)+CINT(NX)%TP(KX)%MAS(IS)
              ENDDO
              ENDDO
            ENDIF
          ENDIF
        ELSE
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PIN0  (IL,:,ISI)=CINT(NX)%PN0  (IS)
                PIPHI0(IL,:,ISI)=CINT(NX)%PPHI0(IS)
                PIPSI (IL,:,ISI)=CINT(NX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PINUM(IL,:,ISI)=CINT(NX)%NUM(IS)
              ENDDO
              PIMAS(IL,:,:)=0.
              DO KX=1,KINT
              DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
                PIMAS(IL,:,IS)=PIMAS(IL,:,IS)+CINT(NX)%TP(KX)%MAS(IS)
              ENDDO
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
!-----------------------------------------------------------------------
!     * MASS FRACTION OF EACH EXTERNALLY MIXED AEROSOL TYPE RELATIVE
!     * TO THE TOTAL MASS OF THE EXTERNALLY MIXED AEROSOL.
!
      DO NX=NS0,NSAMPL
        IL=INDH(NX)
        L =INDV(NX)
        IF ( L /= INA ) THEN
          IF ( SDIMOD == 1 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,L,IS,KX)=CINT(NX)%TP(KX)%CONC(IS)
            ENDDO
            ENDDO
          ELSE IF ( SDIMOD == 2 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,L,IS,KX)=CINT(NX)%TP(KX)%MAS(IS)
            ENDDO
            ENDDO
          ENDIF
          IF ( ISAINT > 0 ) THEN
            FRC=SUM(PIFRC(IL,L,:,:),DIM=2)
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              IF ( FRC(IS) > 0. ) THEN
                PIFRC(IL,L,IS,KX)=PIFRC(IL,L,IS,KX)/FRC(IS)
              ELSE
                PIFRC(IL,L,IS,KX)=0.
              ENDIF
            ENDDO
            ENDDO
          ENDIF
        ELSE
          IF ( SDIMOD == 1 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,:,IS,KX)=CINT(NX)%TP(KX)%CONC(IS)
            ENDDO
            ENDDO
          ELSE IF ( SDIMOD == 2 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,:,IS,KX)=CINT(NX)%TP(KX)%MAS(IS)
            ENDDO
            ENDDO
          ENDIF
          IF ( ISAINT > 0 ) THEN
            FRC=SUM(PIFRC(IL,LEVA,:,:),DIM=2)
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              IF ( FRC(IS) > 0. ) THEN
                PIFRC(IL,:,IS,KX)=PIFRC(IL,:,IS,KX)/FRC(IS)
              ELSE
                PIFRC(IL,:,IS,KX)=0.
              ENDIF
            ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDDO
!
!-----------------------------------------------------------------------
!     * DEALLOCATE WORK ARRAY.
!
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(FRC)
      ENDIF
!
      END SUBROUTINE SDCOPYI
