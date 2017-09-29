      SUBROUTINE TRCONC (COACNC,CBCCNC,CASCNC,CMDCNC,CSSCNC,XROW,RHOA, &
                         IAIND,NTRAC,NTRACP,IL1,IL2,ILG,ILEV,ILEVP1,MSG)

      USE SDPARM
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      INTEGER, INTENT(IN), DIMENSION(NTRACP) :: IAIND
      REAL, INTENT(IN), DIMENSION(ILG,ILEV) :: RHOA
      REAL, INTENT(IN), DIMENSION(ILG,ILEVP1,NTRAC) :: XROW
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: COACNC,CBCCNC,CASCNC, &
                                                CMDCNC,CSSCNC
!
!     * INITIALIZATION.
!
      IOFF=ILEVP1-ILEV
      COACNC=0.
      CBCCNC=0.
      CASCNC=0.
      CMDCNC=0.
      CSSCNC=0.
!
!     * ORGANIC CARBON CONCENTRATION.
!
      IF ( ISEXTOC > 0 ) THEN
        DO ISX=1,ISEXTOC
          IS=IEXOC(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            COACNC(IL,L)=COACNC(IL,L)+XROW(IL,L+IOFF,IMLEX)
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTOC > 0 ) THEN
        DO ISX=1,ISINTOC
          IS=IINOC(ISX)
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTOC ) THEN
              IMLIN=IAIND(SINTF%ISAER(IS)%ISM(IST))
              DO IL=IL1,IL2
              DO L=MSG+1,ILEV
                COACNC(IL,L)=COACNC(IL,L)+XROW(IL,L+IOFF,IMLIN)
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     * BLACK CARBON CONCENTRATION.
!
      IF ( ISEXTCBC > 0 ) THEN
        DO ISX=1,ISEXTBC
          IS=IEXBC(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            CBCCNC(IL,L)=CBCCNC(IL,L)+XROW(IL,L+IOFF,IMLEX)
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTBC > 0 ) THEN
        DO ISX=1,ISINTBC
          IS=IINBC(ISX)
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTBC ) THEN
              IMLIN=IAIND(SINTF%ISAER(IS)%ISM(IST))
              DO IL=IL1,IL2
              DO L=MSG+1,ILEV
                CBCCNC(IL,L)=CBCCNC(IL,L)+XROW(IL,L+IOFF,IMLIN)
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     * SULPHATE CONCENTRATION.
!
      IF ( ISEXTSO4 > 0 ) THEN
        DO ISX=1,ISEXTSO4
          IS=IEXSO4(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            CASCNC(IL,L)=CASCNC(IL,L)+XROW(IL,L+IOFF,IMLEX)
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTSO4 > 0 ) THEN
        DO ISX=1,ISINTSO4
          IS=IINSO4(ISX)
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTSO4 ) THEN
              IMLIN=IAIND(SINTF%ISAER(IS)%ISM(IST))
              DO IL=IL1,IL2
              DO L=MSG+1,ILEV
                CASCNC(IL,L)=CASCNC(IL,L)+XROW(IL,L+IOFF,IMLIN)
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     * MINERAL DUST CONCENTRATION.
!
      IF ( ISEXTMD > 0 ) THEN
        DO ISX=1,ISEXTMD
          IS=IEXMD(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            CMDCNC(IL,L)=CMDCNC(IL,L)+XROW(IL,L+IOFF,IMLEX)
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTMD > 0 ) THEN
        DO ISX=1,ISINTMD
          IS=IINMD(ISX)
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTMD ) THEN
              IMLIN=IAIND(SINTF%ISAER(IS)%ISM(IST))
              DO IL=IL1,IL2
              DO L=MSG+1,ILEV
                CMDCNC(IL,L)=CMDCNC(IL,L)+XROW(IL,L+IOFF,IMLIN)
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     * SEA SALT CONCENTRATION.
!
      IF ( ISEXTSS > 0 ) THEN
        DO ISX=1,ISEXTSS
          IS=IEXSS(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            CSSCNC(IL,L)=CSSCNC(IL,L)+XROW(IL,L+IOFF,IMLEX)
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTSS > 0 ) THEN
        DO ISX=1,ISINTSS
          IS=IINSS(ISX)
          DO IST=1,SINTF%ISAER(IS)%ITYPT
            KX=SINTF%ISAER(IS)%ITYP(IST)
            IF ( KX == KINTSS ) THEN
              IMLIN=IAIND(SINTF%ISAER(IS)%ISM(IST))
              DO IL=IL1,IL2
              DO L=MSG+1,ILEV
                CSSCNC(IL,L)=CSSCNC(IL,L)+XROW(IL,L+IOFF,IMLIN)
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     * CONVERT UNITS FROM MASS MIXING RATIOS TO CONCENTRATIONS.
!
      COACNC=COACNC*RHOA
      CBCCNC=CBCCNC*RHOA
      CASCNC=CASCNC*RHOA
      CMDCNC=CMDCNC*RHOA
      CSSCNC=CSSCNC*RHOA
!
      END SUBROUTINE TRCONC
