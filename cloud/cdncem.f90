!>\file 
!>\brief Cloud droplet number concentration based on simple empirical
!>       relationship between cdnc and sulphate concentration.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE CDNCEM(EMCDNC,PEMAS,PEPSI,PIMAS,PIPSI,PIFRC, &
                        RHOA,ILGA,LEVA)
!
      USE SDPARM, ONLY : IEXSO4,IINSO4,ISAEXT,ISAINT,ISEXTSO4,ISINTSO4, &
                         KEXTSO4,KINT,KINTSO4,WAMSUL,WSO4,YNA,YSMALL,YTINY
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA)             :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT)      :: PEMAS !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT)      :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT)      :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                                  !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT)      :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type
                                                                  !< for internally mixed aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA)            :: EMCDNC !< CDNC concentration (per kg of air)
      REAL, DIMENSION(ILGA,LEVA)                         :: SULPH,TERM
      INTEGER :: IS
!
!-----------------------------------------------------------------------
!     * SULPHATE CONCENTRATION (MG/M**3).
!
      SULPH=0.
      IF ( KINTSO4 > 0 ) THEN
        DO IS=1,ISINTSO4
          WHERE ( ABS(PIPSI(:,:,IINSO4(IS))-YNA) > YTINY )
            SULPH=SULPH+PIMAS(:,:,IINSO4(IS)) &
                                         *PIFRC(:,:,IINSO4(IS),KINTSO4)
          ENDWHERE
        ENDDO
      ENDIF
      IF ( KEXTSO4 > 0 ) THEN
        DO IS=1,ISEXTSO4
          WHERE ( ABS(PEPSI(:,:,IEXSO4(IS))-YNA) > YTINY )
            SULPH=SULPH+PEMAS(:,:,IEXSO4(IS))
          ENDWHERE
        ENDDO
      ENDIF
      WHERE ( SULPH > YSMALL )
        SULPH=SULPH*WSO4/WAMSUL*RHOA*1.E+09
      ELSEWHERE
        SULPH=0.
      ENDWHERE
!
!-----------------------------------------------------------------------
!     * CDNC CONCENTRATION (PER KG OF AIR).
!
      TERM=0.3
      EMCDNC=SULPH**TERM
      EMCDNC=EMCDNC*66.*1.E+06/RHOA
!
      END SUBROUTINE CDNCEM
