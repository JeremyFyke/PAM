!>\file 
!>\brief Extracts characteristic non-dimensionalized paricle growth curves
!>       and limits for given initial particle size, supersaturation, and
!>       Koehler parameters.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE CNEXTR (BSP,XP,XPS,TPS,KOP,IRS,IRSMAX,IRDS,IRGS,IBS,&
                         ILGA,LEVA,ISEC,IRSTMAX)
!
      USE CNPARM
!     USE IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      INTEGER, INTENT(IN) :: IRSTMAX !< Number of points in tabulated data 
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: IRDS !< Indices refering to the Koehler parameter ratio-axis of the data
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: IRGS !< Indices refering to the scaled Koehler b-parameter-axis of the data
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: IBS !< Indices refering to the Koehler parameter ratio-axis of the data
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: IRS !< Indices refering to the scaled Koehler b-parameter-axis of the data
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: BSP !< Scaled b-parameter in the koehler equation
      INTEGER, INTENT(IN), DIMENSION(LEVA,ISEC) :: IRSMAX !< Number of points in tabulated data
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISEC) :: XP !< Particle sizes
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC,IRSTMAX) :: XPS !< Scaled particle sizes
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC,IRSTMAX) :: TPS !< Scaled particle growth times
      LOGICAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: KOP !< Flag to indicate whether the upper boundary of the
                                                             !< domain is open to further particle growth.
      INTEGER, DIMENSION(ILGA) :: IRDSL,IRGL,IBSL,IRSL
      REAL, DIMENSION(ILGA) :: BSPL
      INTEGER :: L,IS,IL,IR,IRGST,IRDST,IBSTT,ID,IRST
!
!-----------------------------------------------------------------------
      KOP(:,:,:)=.FALSE.
      DO IS=1,ISEC
      DO L=1,LEVA
!
!       * INTERPOLATE TABULATED DATA TO OBTAIN GROWTH CURVE THAT
!       * INCLUDES XP FOR GIVEN BS-PARAMETER. XP IS THE SCALED
!       * PARTICLE SIZE AND TP THE SCALED GROWTH TIME. PNT AND DER
!       * REFER TO THE INTIAL POINT AND DERIVATIVE WITH RESPECT TO BS,
!       * RESPECTIVELY. INDICES IR... AND IB... REFER TO THE KOEHLER
!       * PARAMETER RATIO- AND BS-AXIS OF THE DATA, WITH BS THE
!       * SCALED B-PARAMETER IN THE KOEHLER EQUATION.
!
        IRDSL(:)=IRDS(:,L,IS)
        IRGL (:)=IRGS(:,L,IS)
        BSPL (:)=BSP (:,L,IS)
        IBSL (:)=IBS (:,L,IS)
        IRSL (:)=IRS (:,L,IS)
        DO IR=1,IRSMAX(L,IS)
        DO IL=1,ILGA
          IRGST=IRGL(IL)
          IF ( IRGST /= IDEF .AND. IR <= IRSL(IL) ) THEN
            IRDST=IRDSL(IL)
            IBSTT=IBSL(IL)
            ID=IDPD(IRGST,IRDST,IBSTT,IR)
            XPS(IL,L,IS,IR)=XPPNT(ID)+BSPL(IL)*XPDER(ID)
! if(.not. IEEE_IS_FINITE(XPS(IL,L,IS,IR)))then
! print '("CNEXTR:XPS(IL,L,IS,IR):",4es12.4,4i4)', XPS(IL,L,IS,IR),XPPNT(ID),BSPL(IL),XPDER(ID), IL,L,IS,IR
! endif
            TPS(IL,L,IS,IR)=TPPNT(ID)+BSPL(IL)*TPDER(ID)
          ENDIF
        ENDDO
        ENDDO
!
!       * SAVE FLAG TO INDICATE WHETHER THE UPPER BOUNDARY OF THE
!       * DOMAIN IS OPEN TO FURTHER PARTICLE GROWTH.
!
        DO IL=1,ILGA
          IRGST=IRGL(IL)
          IF ( IRGST /= IDEF ) THEN
            IRDST=IRDSL(IL)
            IBSTT=IBSL(IL)
            KOP(IL,L,IS)=RGPN(IRGST)%KOPEN(IBSTT,IRDST)
          ENDIF
        ENDDO
!
!       * MAKE SURE PARTICLE SIZE IS NOT SMALLER THAN SMALLEST PARTICLE
!       * SIZE ACCORDING TO THE GROWTH DATA. THIS COULD HAPPEN BECAUSE
!       * OF TRUNCATION ERRORS.
!
        DO IL=1,ILGA
          IRST=IRSL(IL)
          IF ( IRST > 0 ) THEN
            XP(IL,L,IS)=MAX(XP(IL,L,IS),XPS(IL,L,IS,1))
          ENDIF
        ENDDO
      ENDDO
      ENDDO
!      
      END SUBROUTINE CNEXTR
