!>    \file 
!>    \brief Aerosol concentration
!!
!!    @authors K. von Salzen 
!
!-----------------------------------------------------------------------
      SUBROUTINE TRCONC (COACNC,CBCCNC,CASCNC,CMDCNC,CSSCNC,XROW,RHOA, &
                         IAIND,NTRAC,NTRACP,IL1,IL2,ILG,ILEV,ILEVP1,MSG)
!
      USE SDPARM, ONLY : IEXBC,IEXMD,IEXOC,IEXSO4,IEXSS, &
                         IINBC,IINMD,IINOC,IINSO4,IINSS, & 
                         ISEXTBC,ISEXTMD,ISEXTOC,ISEXTSO4,ISEXTSS, &
                         ISINTBC,ISINTMD,ISINTOC,ISINTSO4,ISINTSS, &
                         KINTBC,KINTMD,KINTOC,KINTSO4,KINTSS,SEXTF,SINTF
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN), DIMENSION(NTRACP) :: IAIND !< Aerosol tracer index array
      REAL, INTENT(IN), DIMENSION(ILG,ILEV) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILG,ILEVP1,NTRAC) :: XROW !< Grid-cell mean tracer mass mixing ratio \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: COACNC !< Mass concentration of organic aerosol in air \f$[kg/m^3]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CBCCNC !< Mass concentration of black carbon in air \f$[kg/m^3]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CASCNC !< Mass concentration of ammonium sulphate in air \f$[kg/m^3]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CMDCNC !< Mass concentration of mineral dust in air \f$[kg/m^3]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CSSCNC !< Mass concentration of sea salt in air \f$[kg/m^3]\f$
      INTEGER, INTENT(IN) :: IL1 !< Start index of first horizontal grid cell
      INTEGER, INTENT(IN) :: IL2 !< Index of last horizontal grid cell  
      INTEGER, INTENT(IN) :: ILG !< Horizontal (lat/lon) grid cell index
      INTEGER, INTENT(IN) :: ILEV !< Number of vertical grid cells
      INTEGER, INTENT(IN) :: ILEVP1 !< Number of vertical grid cells
      INTEGER, INTENT(IN) :: MSG !< Array dimension for PLA aerosol calculations 
      INTEGER, INTENT(IN) :: NTRAC !< Number of tracers
      INTEGER, INTENT(IN) :: NTRACP !< Number of aerosol tracers
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IS, IL, L, IST, KX, IOFF, ISX, IMLEX, IMLIN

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
!     Organic carbon concentration.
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
!     Black carbon concentration.
!
      IF ( ISEXTBC > 0 ) THEN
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
!     Sulphate concentration.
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
!     Mineral dust concentration.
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
!     Sea salt concentration.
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
!     Convert units from mass mixing ratios to concentrations.
!
      COACNC=COACNC*RHOA
      CBCCNC=CBCCNC*RHOA
      CASCNC=CASCNC*RHOA
      CMDCNC=CMDCNC*RHOA
      CSSCNC=CSSCNC*RHOA
!
      END SUBROUTINE TRCONC
