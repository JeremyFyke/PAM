!>    \file
!>    \brief Radiation parameters (load, effective radius, effective variance) 
!>           for internally mixed particles
!! 
!!    @author K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE RADPARI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0, &
                         PIWETRC,PIDDN,PIRE,PIVE,PILOAD, &
                         PIFRC,FR1,FR2,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * NOV 21/2012 - K. VON SALZEN    REMOVE EXTERNALLY MIXED AEROSOL
!     * JAN 17/2012 - K. VON SALZEN    BASED ON SSRAD
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE 
!
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed
                                                              !< aerosol \f$[1/kg]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed 
                                                              !< aerosol \f$[kg/kg]\f$ 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIWETRC !< Total/wet paricle radius \f$[m]\f$, int. mixture 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIDDN !< (Dry) density for internally mixed aerosol particles
                                                              !< \f$[kg/m^3]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, 
                                                             !< amplitude) int. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
                                                              !< mode size) int. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, 
                                                               !< width), int. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of 
                                                                !< the size sections for internally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIDPHI0 !< Dry particle radius in the centres of the size
                                                                !< sections for internally mixed aerosol \f$[m]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type 
                                                                   !< for internally mixed aerosol
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: PIRE !< Effective radius
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: PIVE !< Effective variance
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: PILOAD !< Load
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: FR1 !< Mass fraction 1
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: FR2 !< Mass fraction 2
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction 
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!
!     INTERNAL WORK VARIABLES
!
      REAL,  DIMENSION(ILGA,LEVA) :: TRE,TVE,TLOAD,ATMP1,ATMP2,ATMP3
      INTEGER :: IS
!
!-----------------------------------------------------------------------
!     * INITIALIZATIONS.
!
      IF ( KINT > 0 ) THEN
        FR1=1.
        FR2=0.
        PILOAD=0.
        PIRE=0.
        PIVE=0.
      ENDIF
!
!     Internally mixed aerosol.
!
      IF ( KINT > 0 ) THEN
        CALL EFFRV(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0, &
                   PIWETRC,PIDRYRC,PIDDN,TLOAD,TRE,TVE,ILGA,LEVA, &
                   ISAINT)
        PILOAD=TLOAD
        PIRE=TRE
        PIVE=TVE
!
!       Mass fractions for ammonium sulphate and black carbon.
!
        ATMP1=0.
        ATMP2=0.
        ATMP3=0.
        DO IS=1,ISAINT
          ATMP1=ATMP1+PIMAS(:,:,IS)
        ENDDO
        IF ( KINTSO4 > 0 ) THEN
          DO IS=1,ISAINT
            ATMP2=ATMP2+PIMAS(:,:,IS)*PIFRC(:,:,IS,KINTSO4)
          ENDDO
        ENDIF
        IF ( KINTBC > 0 ) THEN
          DO IS=1,ISAINT
            ATMP3=ATMP3+PIMAS(:,:,IS)*PIFRC(:,:,IS,KINTBC)
          ENDDO
        ENDIF
        WHERE ( ATMP1 > YTINY )
          FR1=MAX(ATMP2/ATMP1,0.)
          FR2=MAX(ATMP3/ATMP1,0.)
        ENDWHERE
        ATMP1=FR1+FR2
        WHERE ( ATMP1 > .9999 )
          ATMP2=1./ATMP1
          FR1=FR1*ATMP2
          FR2=FR2*ATMP2
        ENDWHERE
      ENDIF
!
      END SUBROUTINE RADPARI
