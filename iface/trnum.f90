!> \file
!>
!> \brief Aerosol number concentration and burden
!>
!> @author Knut von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE TRNUM (CSSN,CMDN,CINN,VSSN,VMDN,VINN,XROW,RHOA, &
                        IAIND,DSHJ,PRESSG,GRAV,NTRAC,NTRACP, &
                        IL1,IL2,ILG,ILEV,ILEVP1,MSG)
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN), DIMENSION(NTRACP) :: IAIND !< Aerosol tracer index array
      REAL, INTENT(IN), DIMENSION(ILG) :: PRESSG !< Surface pressure
      REAL, INTENT(IN), DIMENSION(ILG,ILEV) :: DSHJ !< Vertical depth of the grid cells (hybrid variable)
      REAL, INTENT(IN), DIMENSION(ILG,ILEV) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILG,ILEVP1,NTRAC) :: XROW !< Grid-cell mean tracer mass mixing ratio \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CMDN !< Number concentration of mineral dust aerosol in air \f$[cm^{-3}]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CSSN !< Number concentration of sea salt aerosol in air \f$[cm^{-3}]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV) :: CINN !< Number concentration of internally mixed aerosol in air \f$[cm^{-3}]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VMDN !< Number load mineral dust \f$[m^{-2}]\f$ 
      REAL, INTENT(OUT), DIMENSION(ILG) :: VSSN !< Number load sea salt \f$[m^{-2}]\f$
      REAL, INTENT(OUT), DIMENSION(ILG) :: VINN !< Number load internally mixed aerosol \f$[m^{-2}]\f$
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
      INTEGER :: IS, IL, L, IOFF, ISX, INLEX, INLINS, INLINF
!
!     * INITIALIZATION.
!
      IOFF=ILEVP1-ILEV
      CMDN=0.
      CSSN=0.
      CINN=0.
      VMDN=0.
      VSSN=0.
      VINN=0.
!
!>    Externally mixed sea salt number concentration and burden.
!
      IF ( ISEXTSS > 0 ) THEN
        DO ISX=1,ISEXTSS
          IS=IEXSS(ISX)
          INLEX=IAIND(SEXTF%ISAER(IS)%ISN)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            CSSN(IL,L)=CSSN(IL,L)+XROW(IL,L+IOFF,INLEX)
            VSSN(IL)=VSSN(IL)+XROW(IL,L+IOFF,INLEX) &
                             *PRESSG(IL)*DSHJ(IL,L)/GRAV
          ENDDO
          ENDDO
        ENDDO
      ENDIF
!
!>    Externally mixed mineral dust number concentration and burden.
!
      IF ( ISEXTMD > 0 ) THEN
        DO ISX=1,ISEXTMD
          IS=IEXMD(ISX)
          INLEX=IAIND(SEXTF%ISAER(IS)%ISN)
          DO IL=IL1,IL2
          DO L=MSG+1,ILEV
            CMDN(IL,L)=CMDN(IL,L)+XROW(IL,L+IOFF,INLEX)
            VMDN(IL)=VMDN(IL)+XROW(IL,L+IOFF,INLEX) &
                             *PRESSG(IL)*DSHJ(IL,L)/GRAV
          ENDDO
          ENDDO
        ENDDO
      ENDIF
!
!>    Internally mixed aerosol number concentration and burden.
!
      IF ( ISAINT > 0 ) THEN
        INLINS=IAIND(INSIN)
        INLINF=IAIND(INFIN)
        DO IS=INLINS,INLINF
        DO IL=IL1,IL2
        DO L=MSG+1,ILEV
          CINN(IL,L)=CINN(IL,L)+XROW(IL,L+IOFF,IS)
          VINN(IL)=VINN(IL)+XROW(IL,L+IOFF,IS) &
                                 *PRESSG(IL)*DSHJ(IL,L)/GRAV
        ENDDO
        ENDDO
        ENDDO
      ENDIF
!
!>    Convert units from mass mixing ratios to concentrations per cm3.
!
      CMDN=CMDN*RHOA*1.E-06
      CSSN=CSSN*RHOA*1.E-06
      CINN=CINN*RHOA*1.E-06
!
      END SUBROUTINE TRNUM
