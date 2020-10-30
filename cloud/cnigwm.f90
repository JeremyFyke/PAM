!>\file 
!>\brief Residual for calculation of droplet growth from changes
!>       in environmental conditions and aerosol concentrations. Results
!>       of this subroutine are used to determine the supersaturation.
!>       for use with scaled version of the growth equation.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE CNIGWM(FRES,SVN,SV,QRC,QRVN,RSN,TEMPN,CERC,CESC, &
                        CEWMASS,CEWETRN,CEWETRB,CIWMASS,CIWETRN, &
                        CIWETRB,CIRC,CISC,CEBK,CETSCL,CERAT,CEIRD, &
                        CEN0,CEPSI,CEMOM2,CEMOM3,CEMOM4,CEMOM5,CEMOM6, &
                        CEMOM7,CEMOM8,CIBK,CITSCL,CIRAT,CIIRD,CIN0, &
                        CIPSI,CIMOM2,CIMOM3,CIMOM4,CIMOM5,CIMOM6, &
                        CIMOM7,CIMOM8,HLST,DHDT,QR,DRDT,ZH,PRES,AK, &
                        SVI,DT,ILGA,LEVA,CEMOD1,CEMOD2,CEMOD3,CIMOD1, &
                        CIMOD2,CIMOD3)
!
      USE SDPARM, ONLY : ISWEXT,SEXTF
      USE SCPARM, ONLY : CEDRYRB,CIDRYRB,ISESC,ISEXT,ISEXTB,ISINT,ISINTB
      USE FPDEF,  ONLY : R8
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DT !< Model time step \f$[s]\f$
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEBK 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIBK 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEWETRB !< Radius for wet externally mixed aerosol particles
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIWETRB !< Radius for wet internally mixed aerosol particles
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: AK !<  A-term in Koehler equation (for curvature effect)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DRDT !< Total water mass mixing ratio tendency
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DHDT !< Total energy 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: SV !< Vertical profile of supersaturation
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: QR !< Total water mixing ratio
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: HLST !< Liquid water static energy
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: ZH !< Height of grid cell centres
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: PRES !< Pressure
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: SVI !< Vertical profile of supersaturation
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) (ext. mixture) for sub-grid sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) (ext. mixture) for sub-grid sections
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM2 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM3
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM4
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM5
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM6
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM7
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISEXT) :: CEMOM8
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) (int. mixture) for sub-grid sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) (int. mixture) for sub-grid sections
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM2 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM3
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM4
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM5
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM6
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM7
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISINT) :: CIMOM8
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CETSCL !< Growth time scale parameter for externally mixed aerosols
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CERAT !< Koehler parameter ratio for externally mixed aerosols
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CEIRD
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CITSCL !< Growth time scale parameter for internally mixed aerosols 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CIRAT !< Koehler parameter ratio for internally mixed aerosols
      INTEGER, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CIIRD
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOD1
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOD2
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOD3
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOD1 
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOD2
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOD3
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CERC !< Critical particle radius for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CESC !< Critical particle supersaturation for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEWETRN !< Radius for wet externally mixed aerosol particles
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIRC !< Critical particle radius for internally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CISC !< Critical particle supersaturation for internally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIWETRN !< Radius for wet internally mixed aerosol particles
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXT) :: CEWMASS !< Water content for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINT) :: CIWMASS !< Water content for internally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: QRC !< Cloud water mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FRES !< Residual  
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RSN !< saturated mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: TEMPN !< Temperature \f$[K]\f$ 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: QRVN !< Water vapour mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: SVN !< Supersaturation 
      REAL, PARAMETER :: YSSEC=0.999
      REAL, PARAMETER :: YGRWL=1000.
      LOGICAL, PARAMETER :: KCOR=.TRUE.
!      LOGICAL, PARAMETER :: KCOR=.FALSE.
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IS, ISC, KX, KXM, IST
!
!-----------------------------------------------------------------------
!     * INITIALIZATION OF DIAGNOSTIC RESULTS.
!
      IF ( ISEXTB > 0 ) THEN
        CEMOD1=0
        CEMOD2=0
        CEMOD3=1
      ENDIF
      IF ( ISINTB > 0 ) THEN
        CIMOD1=0
        CIMOD2=0
        CIMOD3=1
      ENDIF
!
!     * INTEGRATE GROWTH EQUATION.
!
      IF ( ISEXTB > 0 ) THEN
        CALL CNIGGE(CEWETRN,CERC,CESC,CEWETRB,CEBK,CETSCL,SV,AK, &
                    SVI,CERAT,CEIRD,CEDRYRB,DT,ILGA,LEVA,ISEXTB, &
                    CEMOD1,CEMOD2,CEMOD3)
        CEWETRB=CEWETRN
      ENDIF
      IF ( ISINTB > 0 ) THEN
        CALL CNIGGE(CIWETRN,CIRC,CISC,CIWETRB,CIBK,CITSCL,SV,AK, &
                    SVI,CIRAT,CIIRD,CIDRYRB,DT,ILGA,LEVA,ISINTB, &
                    CIMOD1,CIMOD2,CIMOD3)
        CIWETRB=CIWETRN
      ENDIF
!
      IF ( KCOR ) THEN
!
!       * LIMIT DROPLET GROWTH TO PHYSICALLY REASONABLE RANGE.
!
        DO IS=1,ISEXTB
          CEWETRB(:,:,IS)=MIN(CEWETRB(:,:,IS),YGRWL*CEDRYRB(IS))
        ENDDO
        DO IS=1,ISINTB
          CIWETRB(:,:,IS)=MIN(CIWETRB(:,:,IS),YGRWL*CIDRYRB(IS))
        ENDDO
!
!       * DO NOT ALLOW SMALLER PARTICLES TO OVERTAKE LARGER PARTICLES.
!       * PREVENT THIS BY LIMITING THE GROWTH FOR THE SMALLER PARTICLES,
!       * IF NECESSARY. THIS MAY OCCUR OWING TO NUMERICAL TRUNCATION
!       * ERRORS FOR THE DROPLET GROWTH CALCULATIONS.
!
        IF ( ISEXTB > 0 ) THEN
          ISC=ISEXTB+1
          DO IS=ISWEXT,2,-1
            KX=SEXTF%ISWET(IS)%ITYP
            KXM=SEXTF%ISWET(IS-1)%ITYP
            DO IST=1,ISESC
              ISC=ISC-1
              WHERE ( CEWETRB(:,:,ISC-1) >= CEWETRB(:,:,ISC) )
                CEWETRB(:,:,ISC-1)=YSSEC*CEWETRB(:,:,ISC)
              ENDWHERE
            ENDDO
            IF ( KXM /= KX ) THEN
              ISC=ISC-1
            ENDIF
          ENDDO
          DO IST=1,ISESC
            ISC=ISC-1
            WHERE ( CEWETRB(:,:,ISC-1) >= CEWETRB(:,:,ISC) )
              CEWETRB(:,:,ISC-1)=YSSEC*CEWETRB(:,:,ISC)
            ENDWHERE
          ENDDO
        ENDIF
        IF ( ISINTB > 0 ) THEN
          DO IS=ISINTB,2,-1
            WHERE ( CIWETRB(:,:,IS-1) >= CIWETRB(:,:,IS) )
              CIWETRB(:,:,IS-1)=YSSEC*CIWETRB(:,:,IS)
            ENDWHERE
          ENDDO
        ENDIF
      ENDIF
!
!-----------------------------------------------------------------------
!     * CALCULATE AMOUNT OF CONDENSED WATER.
!
      CALL SCWATM(QRC,CEWMASS,CIWMASS,CEN0,CEPSI,CEWETRB,CEMOM2, &
                  CEMOM3,CEMOM4,CEMOM5,CEMOM6,CEMOM7,CEMOM8, &
                  CIN0,CIPSI,CIWETRB,CIMOM2,CIMOM3,CIMOM4,CIMOM5, &
                  CIMOM6,CIMOM7,CIMOM8,ILGA,LEVA)
!
!-----------------------------------------------------------------------
!     * IMPLIED SUPERSATURATION FOR GIVEN CLOUD WATER CONTENT.
!
      CALL CNSBND(SVN,QRVN,RSN,TEMPN,QRC,HLST,DHDT,QR, &
                  DRDT,ZH,PRES,DT,ILGA,LEVA)
!
!-----------------------------------------------------------------------
!     * RESIDUAL SUPERSATURATION.
!
      FRES=SVN-SV
!
      END SUBROUTINE CNIGWM
