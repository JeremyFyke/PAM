!>    \file 
!>
!>    \brief Input and saving of initial aerosol size disitribution information.
!>
!>    \author
!>    K. von Salzen 
!
!-----------------------------------------------------------------------
!
      SUBROUTINE SDINIT(NSAMPL,ISMOD)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * APR 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDI
      USE SDPARM
!
      IMPLICIT NONE 
!
      INTEGER :: ISMOD  !< 
      INTEGER :: NSAMPL !< Number of samples 
      INTEGER :: IS, KX, NX, NSAMPL, ICNTE, ICNTI1, ICNTI2, ICNTI2R, ISMOD
      NAMELIST /INIT/ BEXT,BINT,SDIMOD
!
!-----------------------------------------------------------------------
!>    Check if arrays are sufficiently large. Increase array
!>    dimensions in module SDI if this error occurs.
!
      IF ( KMAX < KEXT .OR. KMAX < KINT ) THEN
        CALL XIT ('SDINIT',-1)
      ENDIF
      IF ( ISMAX < AINTF%ISEC ) THEN
        CALL XIT ('SDINIT',-2)
      ENDIF
      DO KX=1,KEXT
        IF ( ISMAX < AEXTF%TP(KX)%ISEC ) THEN
          CALL XIT ('SDINIT',-3)
        ENDIF
      ENDDO
!-----------------------------------------------------------------------
!>    Initialize work and io arrays and allocate memory.
!
      SDIMOD=INA
      DO NX=1,NMAX
      DO IS=1,ISMAX
        DO KX=1,KMAX
          BEXT(NX)%TP(KX)%PN0(IS)=YNAI
          BEXT(NX)%TP(KX)%PPHI0(IS)=YNAI
          BEXT(NX)%TP(KX)%PPSI(IS)=YNAI
          BEXT(NX)%TP(KX)%NUM(IS)=YNAI
          BEXT(NX)%TP(KX)%MAS(IS)=YNAI
          BINT(NX)%TP(KX)%CONC(IS)=YNAI
          BINT(NX)%TP(KX)%MAS(IS)=YNAI
        ENDDO
        BINT(NX)%PN0(IS)=YNAI
        BINT(NX)%PPHI0(IS)=YNAI
        BINT(NX)%PPSI(IS)=YNAI
        BINT(NX)%NUM(IS)=YNAI
      ENDDO
      ENDDO
      DO NX=1,NMAX
      DO IS=1,ISMAX
        DO KX=1,KMAX
          CEXT(NX)%TP(KX)%PN0(IS)=YNAI
          CEXT(NX)%TP(KX)%PPHI0(IS)=YNAI
          CEXT(NX)%TP(KX)%PPSI(IS)=YNAI
          CEXT(NX)%TP(KX)%NUM(IS)=YNAI
          CEXT(NX)%TP(KX)%MAS(IS)=YNAI
          CINT(NX)%TP(KX)%CONC(IS)=YNAI
          CINT(NX)%TP(KX)%MAS(IS)=YNAI
        ENDDO
        CINT(NX)%PN0(IS)=YNAI
        CINT(NX)%PPHI0(IS)=YNAI
        CINT(NX)%PPSI(IS)=YNAI
        CINT(NX)%NUM(IS)=YNAI
      ENDDO
      ENDDO
!
!-----------------------------------------------------------------------
!>    Read namelist.
!
      OPEN(10,FILE='OUT1')
      READ(10,NML=INIT)
      CLOSE(10)
!
!-----------------------------------------------------------------------
!>    Copy input data.
!
      NSAMPL=0
      IF ( SDIMOD == 1 ) THEN
        DO NX=1,NMAX
!
!>        Check input data if consistent with specification of aerosol
!>        types and size distribution.
!
          ICNTE=0
          DO KX=1,KEXT
          DO IS=1,AEXTF%TP(KX)%ISEC
            IF ( ABS(BEXT(NX)%TP(KX)%PN0  (IS)-YNAI) > YTINY ) &
                                                       ICNTE=ICNTE+1
            IF ( ABS(BEXT(NX)%TP(KX)%PPHI0(IS)-YNAI) > YTINY ) &
                                                       ICNTE=ICNTE+1
            IF ( ABS(BEXT(NX)%TP(KX)%PPSI (IS)-YNAI) > YTINY ) &
                                                       ICNTE=ICNTE+1
          ENDDO
          ENDDO
          ICNTI1=0
          DO IS=1,AINTF%ISEC
            IF ( ABS(BINT(NX)%PN0  (IS)-YNAI) > YTINY ) &
                                                     ICNTI1=ICNTI1+1
            IF ( ABS(BINT(NX)%PPHI0(IS)-YNAI) > YTINY ) &
                                                     ICNTI1=ICNTI1+1
            IF ( ABS(BINT(NX)%PPSI (IS)-YNAI) > YTINY ) &
                                                     ICNTI1=ICNTI1+1
          ENDDO
          ICNTI2=0
          ICNTI2R=0
          DO KX=1,KINT
          DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
            ICNTI2R=ICNTI2R+1
            IF ( ABS(BINT(NX)%TP(KX)%CONC(IS)-YNAI) > YTINY ) &
                                                     ICNTI2=ICNTI2+1
          ENDDO
          ENDDO
          IF (      ICNTE == 3*ISAEXT .AND. ICNTI1 == 3*ISAINT &
              .AND. ICNTI2 == ICNTI2R                            ) THEN
!
!>          Reorder input data in order to avoid potential holes in the
!>          input data.
!
            NSAMPL=NSAMPL+1
            DO KX=1,KEXT
            DO IS=1,AEXTF%TP(KX)%ISEC
              CEXT(NSAMPL)%TP(KX)%PN0  (IS)=BEXT(NX)%TP(KX)%PN0  (IS)
              CEXT(NSAMPL)%TP(KX)%PPHI0(IS)=BEXT(NX)%TP(KX)%PPHI0(IS)
              CEXT(NSAMPL)%TP(KX)%PPSI (IS)=BEXT(NX)%TP(KX)%PPSI (IS)
            ENDDO
            ENDDO
            DO IS=1,AINTF%ISEC
              CINT(NSAMPL)%PN0  (IS)=BINT(NX)%PN0  (IS)
              CINT(NSAMPL)%PPHI0(IS)=BINT(NX)%PPHI0(IS)
              CINT(NSAMPL)%PPSI (IS)=BINT(NX)%PPSI (IS)
            ENDDO
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              CINT(NSAMPL)%TP(KX)%CONC(IS)=BINT(NX)%TP(KX)%CONC(IS)
            ENDDO
            ENDDO
          ENDIF
        ENDDO
      ELSE IF ( SDIMOD == 2 ) THEN
        DO NX=1,NMAX
!
!>        Check input data if consistent with specification of aerosol
!>        types and size distribution.
!
          ICNTE=0
          DO KX=1,KEXT
          DO IS=1,AEXTF%TP(KX)%ISEC
            IF ( ABS(BEXT(NX)%TP(KX)%NUM(IS)-YNAI) > YTINY ) &
                                                       ICNTE=ICNTE+1
            IF ( ABS(BEXT(NX)%TP(KX)%MAS(IS)-YNAI) > YTINY ) &
                                                       ICNTE=ICNTE+1
          ENDDO
          ENDDO
          ICNTI1=0
          DO IS=1,AINTF%ISEC
            IF ( ABS(BINT(NX)%NUM(IS)-YNAI) > YTINY ) ICNTI1=ICNTI1+1
          ENDDO
          ICNTI2=0
          ICNTI2R=0
          DO KX=1,KINT
          DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
            ICNTI2R=ICNTI2R+1
            IF ( ABS(BINT(NX)%TP(KX)%MAS(IS)-YNAI) > YTINY ) &
                                                     ICNTI2=ICNTI2+1
          ENDDO
          ENDDO
          IF (      ICNTE == 2*ISAEXT .AND. ICNTI1 == ISAINT &
              .AND. ICNTI2 == ICNTI2R                            ) THEN
!
!>          Reorder input data in order to avoid potential holes in the
!>          input data.
!
            NSAMPL=NSAMPL+1
            DO KX=1,KEXT
            DO IS=1,AEXTF%TP(KX)%ISEC
              CEXT(NSAMPL)%TP(KX)%NUM(IS)=BEXT(NX)%TP(KX)%NUM(IS)
              CEXT(NSAMPL)%TP(KX)%MAS(IS)=BEXT(NX)%TP(KX)%MAS(IS)
            ENDDO
            ENDDO
            DO IS=1,AINTF%ISEC
              CINT(NSAMPL)%NUM(IS)=BINT(NX)%NUM(IS)
            ENDDO
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              CINT(NSAMPL)%TP(KX)%MAS(IS)=BINT(NX)%TP(KX)%MAS(IS)
            ENDDO
            ENDDO
          ENDIF
        ENDDO
      ELSE
        CALL XIT('SDINIT',-4)
      ENDIF
!
!-----------------------------------------------------------------------
!>    Check number of aerosol samples.
!
      IF ( NSAMPL==0 ) THEN
        CALL XIT('SDINIT',-5)
        WRITE(6,'(A34)') 'NO VALID AEROSOL DATA IN FILE INIT'
      ENDIF
      ISMOD=SDIMOD
!
      END SUBROUTINE SDINIT
