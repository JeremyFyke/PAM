!>\file 
!>\brief Mapping of the PLA size distribution onto a piecewise linear size
!>       distribution with doubling of volume between section boundaries
!>       for coagulation calculations.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE SDMAP(FIL1,FIL2,FIDDN,FIFRC,FIVOLW,FIVOLA,FIPHIC,VOLGF, &
                       PIDDN,PIFRC,PIWETRC,PIMAS,PIPSI,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE FPDEF
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                             !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIWETRC !< Total/wet paricle radius \f$[m\f$, int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PIDDN !< Density of dry aerosol particle \f$[kg/m^3]\f$, internal mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol species mass fraction
      REAL(R8), INTENT(INOUT), DIMENSION(ILGA,LEVA,ISFINT) :: FIL1 !< Particle size at lower boundary of section
      REAL(R8), INTENT(INOUT), DIMENSION(ILGA,LEVA,ISFINT) :: FIL2 !< Particle size at lower boundary of section
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) ::   VOLGF !< Volume growth factor
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFINT) :: FIPHIC !< Section width
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFINT) :: FIDDN !< Density of dry aerosol particle \f$[kg/m^3]\f$, internal mixture
                                                              !< for coagulation calculations
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFINTB) :: FIVOLW !< Volume
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFINT,KINT) :: FIFRC !< Aerosol species mass fraction for coagulation calculations
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFTRI) :: FIVOLA !< Volume
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA,ISFTRI) :: TERM
      REAL, DIMENSION(ILGA,LEVA,ISFTRI) :: FIPHIA0
      REAL, DIMENSION(ILGA,LEVA) :: TOTM,TOTX,GRWTHF,DPHIT
      LOGICAL, DIMENSION(ILGA,LEVA) :: KOK
      INTEGER :: IS,IST,ISC,ITRI,IK
      REAL :: R03
!
!-----------------------------------------------------------------------
!     * MASS-WEIGHTED PARTICLE SIZE GROWTH FACTOR. IN THE FOLLOWING,
!     * IT IS APPLIED TO ALL SIZE SECTIONS SO THAT THERE ARE NO
!     * OVERLAPPING SIZE SECTIONS FOR THE WET SIZE DISTRIBUTION. NOTE
!     * THAT THE CODE CURRENTLY DOES NOT PERMIT DIFFERENT GROWTH
!     * FACTORS FOR INDIVIDUAL SECTIONS.
!
      TOTM=0.
      TOTX=0.
      KOK=.TRUE.
      DO IS=1,ISAINT
        WHERE ( ABS(PIPSI(:,:,IS)-YNA) > YTINY )
          TOTX(:,:)=TOTX(:,:)+MAX(PIWETRC(:,:,IS)/PIDRYRC(IS),1.) &
                                 *PIMAS(:,:,IS)
          TOTM(:,:)=TOTM(:,:)+PIMAS(:,:,IS)
        ELSEWHERE
          KOK(:,:)=.FALSE.
        ENDWHERE
      ENDDO
      GRWTHF=1.
      WHERE ( 2+ABS(EXPONENT(TOTX) - EXPONENT(TOTM)) &
             < MAXEXPONENT(TOTX) .AND. TOTM/=0. .AND. KOK )
        GRWTHF=MAX(TOTX/TOTM,1.)
      ENDWHERE
!
      DPHIT=LOG(GRWTHF)
      VOLGF=GRWTHF**3.
!
!     * PARTICLE SIZE AT LOWER BOUNDARY OF EACH SECTION AND SECTION
!     * WIDTH.
!
      DO IS=1,ISFINTB
        FIVOLW(:,:,IS)=FIDRYVB(IS)*VOLGF(:,:)
      ENDDO
      DO IS=1,ISFINT
        FIL1  (:,:,IS)=FIL1(:,:,IS)/VOLGF(:,:)
        FIL2  (:,:,IS)=FIL2(:,:,IS)/VOLGF(:,:)**2
        FIPHIC(:,:,IS)=FIPHI(IS)%VL+DPHIT(:,:)+.5*COAGP%DPSTAR
      ENDDO
!
!     * COPY PLA PARAMETERS INTO CORRESPONDING ARRAYS FOR COAGULATION
!     * CALCULATIONS.
!
      ISC=0
      DO IS=1,ISAINT
      DO IST=1,COAGP%ISEC
        ISC=ISC+1
        FIDDN (:,:,ISC)  =PIDDN (:,:,IS)
        FIFRC (:,:,ISC,:)=PIFRC (:,:,IS,:)
      ENDDO
      ENDDO
      ITRI=0
      DO IS=1,ISFINT
      DO IK=1,IS
        ITRI=ITRI+1
        FIPHIA0(:,:,ITRI)=FIPHIB0(IS,IK)+DPHIT(:,:)
      ENDDO
      ENDDO
      TERM=3.*FIPHIA0
      FIVOLA=EXP(TERM)
      R03=R0**3
      FIVOLA=R03*FIVOLA
!
      END SUBROUTINE SDMAP
