!>\file 
!>\brief Calculates supersaturation for given cloud water content based
!>       on conservation of energy and water.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE CNSBND(SVI,QRVN,RSN,TEMPN,QRC,HLST,DHDT,QR, &
                        DRDT,ZH,PRES,DT,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * JUN 20/2008 - K.VONSALZEN   ADD OPTION TO USE LIQUID WATER
!                                   STATIC ENERGY IN ADDITION TO MOIST
!                                   STATIC ENERGY.
!     * AUG 25/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE CNPARM
      USE SDPHYS
      USE FPDEF
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: QR !< Total water mixing ratio
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: DRDT !< Total water mass mixing ratio tendency
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: HLST !< Liquid water static energy
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: DHDT !< Total energy
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: ZH !< Height of grid cell centres
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: PRES !< Pressure
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: QRC !< Cloud water mixing ratio
      REAL, INTENT(IN ), DIMENSION(ILGA,LEVA) :: DT !< Model time step \f$[s]\f$ 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RSN !< Updated saturated mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: TEMPN !< Updated temperature
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: QRVN !< Updated water vapour mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: SVI !< Supersaturation
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA) :: RELH,TMP1,TMP2,TMP3,ESW,QRCT
      REAL, PARAMETER :: YEPSM=0.999
      INTEGER :: L,IL,I,K
!
!-----------------------------------------------------------------------
!
!     * MAKE SURE CLOUD WATER MIXING RATIO DOES NOT EXCEED
!     * TOTAL WATER MIXING RATIO.
!
      QRCT=QRC
      TMP1=QR+DRDT*DT
      WHERE ( QRCT >= TMP1 )
        QRCT=YEPSM*TMP1
      ENDWHERE
!
!     * UPDATE WATER VAPOUR AND TEMPERATURE. EITHER MOIST STATIC
!     * ENERGY OR LIQUID/ICE WATER STATIC ENERGY IS USED, DEPENDING
!     * ON THE MODEL INPUT.
!
      QRVN=QR+DRDT*DT-QRCT
      IF ( KNORM ) THEN
        TEMPN=(HLST+DHDT*DT-RL*QRVN-GRAV*ZH)/CPRES
      ELSE
        TEMPN=(HLST+DHDT*DT+RL*QRCT-GRAV*ZH)/CPRES
      ENDIF
      TEMPN = MAX(TEMPN, 180.)                                  ! AR: set lower limit for temperature as 180K
!
!     * UPDATE SATURATION MIXING RATIO.
!
      IF ( KSATF ) THEN
        IF ( KDBL ) THEN
          TMP3=RW1+RW2/TEMPN
          TMP1=EXP(TMP3)
          TMP3=RW3
          TMP2=TEMPN**TMP3
        ELSE
          TMP3=RW1+RW2/TEMPN
          TMP1=EXP(TMP3)
          TMP3=RW3
          TMP2=TEMPN**TMP3
        ENDIF
        ESW=1.E+02*TMP1*TMP2
      ELSE
        DO L=1,LEVA
        DO IL=1,ILGA
          ESW(IL,L)=1.E+02*EXP(PPA-PPB/TEMPN(IL,L))
        ENDDO
        ENDDO
      ENDIF
      WHERE ( ABS(PRES-ESW) > YSMALL )
        RSN=EPS1*ESW/(PRES-ESW)
      ELSEWHERE
        RSN=YLARGE
      ENDWHERE
!
!     * IMPLIED RELATIVE HUMIDITY AND SUPERSATURATION FOR GIVEN
!     * TEMPERATURE AND WATER VAPOUR.
!
      WHERE ( ABS(RSN-YLARGE) > YSMALL )
        RELH=QRVN/RSN*(1.+RSN/EPS1)/(1.+QRVN/EPS1)
      ELSEWHERE
        RELH=0.
      ENDWHERE
      SVI=RELH-1.
!
      END SUBROUTINE CNSBND
