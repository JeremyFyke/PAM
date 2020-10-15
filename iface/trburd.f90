!> \file
!> \brief Aerosol mass burden
!! 
!! @author Knut von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE TRBURD (VOABRD,VBCBRD,VASBRD,VMDBRD,VSSBRD,XROW,IAIND, &
                         DSHJ,PRESSG,GRAV,NTRAC,NTRACP,IL1,IL2,ILG,ILEV, &
                         ILEVP1,MSG)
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
      REAL, INTENT(IN), DIMENSION(ILG) :: PRESSG !< Surface pressure
      REAL, INTENT(IN), DIMENSION(ILG,ILEV) :: DSHJ !< Vertical depth of the grid cells (hybrid variable)
      REAL, INTENT(IN), DIMENSION(ILG,ILEVP1,NTRAC) :: XROW !< Grid-cell mean tracer mass mixing ratio \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VOABRD !< Load of organic aerosol mass \f$[kg/m^2]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VBCBRD !< Load of black carbon aerosol mass \f$[kg/m^2]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VASBRD !< Load of ammonium sulphate aerosol mass \f$[kg/m^2]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VMDBRD !< Load of mineral dust aerosol mass \f$[kg/m^2]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VSSBRD !< Load of seai salt aerosol mass \f$[kg/m^2]\f$
      REAL, INTENT(IN) :: GRAV !<  Gravtiational acceleration \f$[m/s^2]\f$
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
      INTEGER :: IS, IL, L, IOFF, ISX, IST, KX, IMLEX, IMLIN
!
!     * INITIALIZATION.
!
      IOFF=ILEVP1-ILEV
      VOABRD=0.
      VBCBRD=0.
      VASBRD=0.
      VMDBRD=0.
      VSSBRD=0.
!
!     Organic carbon burden.
!
      IF ( ISEXTOC > 0 ) THEN
        DO ISX=1,ISEXTOC
          IS=IEXOC(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            VOABRD(IL)=VOABRD(IL) &
                      +XROW(IL,L+IOFF,IMLEX)*PRESSG(IL)*DSHJ(IL,L)/GRAV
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
                VOABRD(IL)=VOABRD(IL) &
                      +XROW(IL,L+IOFF,IMLIN)*PRESSG(IL)*DSHJ(IL,L)/GRAV
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     Black carbon burden.
!
      IF ( ISEXTBC > 0 ) THEN
        DO ISX=1,ISEXTBC
          IS=IEXBC(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            VBCBRD(IL)=VBCBRD(IL) &
                      +XROW(IL,L+IOFF,IMLEX)*PRESSG(IL)*DSHJ(IL,L)/GRAV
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
                VBCBRD(IL)=VBCBRD(IL) &
                      +XROW(IL,L+IOFF,IMLIN)*PRESSG(IL)*DSHJ(IL,L)/GRAV
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     Sulphate burden.
!
      IF ( ISEXTSO4 > 0 ) THEN
        DO ISX=1,ISEXTSO4
          IS=IEXSO4(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            VASBRD(IL)=VASBRD(IL) &
                      +XROW(IL,L+IOFF,IMLEX)*PRESSG(IL)*DSHJ(IL,L)/GRAV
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
                VASBRD(IL)=VASBRD(IL) &
                      +XROW(IL,L+IOFF,IMLIN)*PRESSG(IL)*DSHJ(IL,L)/GRAV
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     Mineral dust burden.
!
      IF ( ISEXTMD > 0 ) THEN
        DO ISX=1,ISEXTMD
          IS=IEXMD(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            VMDBRD(IL)=VMDBRD(IL) &
                      +XROW(IL,L+IOFF,IMLEX)*PRESSG(IL)*DSHJ(IL,L)/GRAV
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
                VMDBRD(IL)=VMDBRD(IL) &
                      +XROW(IL,L+IOFF,IMLIN)*PRESSG(IL)*DSHJ(IL,L)/GRAV
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
!     Sea salt burden.
!
      IF ( ISEXTSS > 0 ) THEN
        DO ISX=1,ISEXTSS
          IS=IEXSS(ISX)
          IMLEX=IAIND(SEXTF%ISAER(IS)%ISM)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            VSSBRD(IL)=VSSBRD(IL) &
                      +XROW(IL,L+IOFF,IMLEX)*PRESSG(IL)*DSHJ(IL,L)/GRAV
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
                VSSBRD(IL)=VSSBRD(IL) &
                      +XROW(IL,L+IOFF,IMLIN)*PRESSG(IL)*DSHJ(IL,L)/GRAV
              ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!
      END SUBROUTINE TRBURD
