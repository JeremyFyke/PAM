!>\file 
!>\brief PM2.5 and PM10 concentrations.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE INTSDPM(FMASS,FMASSD,PNUM,PMAS,PN0,PHI0,PSI, &
                         PHIS0,DPHI0,PFRC,DRYDN,WETRC,DRYRC,RADC, &
                         RHOA,ISN,ILGA,LEVA,ISEC,ISPC)
!
      USE SDPARM, ONLY : DNH2O,R0,YCNST,YNA,YTINY
      USE SDCODE, ONLY : SDINTB
!
      IMPLICIT NONE 
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers 
      INTEGER, INTENT(IN) :: ISN !< Number of particle cutoff sizes
      INTEGER, INTENT(IN) :: ISPC !< Number of chemical species
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHI0 !< Section width
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PNUM !< Aerosol number concentration \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PMAS !< Aerosol (dry) mass concentration \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< First PLA size distribution parameter (\f$n_{0,i}\f$, amplitude)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI !< Second PLA size distribution parameter (\f$\psi_{i}\f$, mode size) 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0 !< Third PLA size distribution parameter (\f$\phi_{0,i}\f$, width)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRC !< Radius for total (wet), externally mixed aerosol particles \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ISEC)           :: DRYRC !< Dry particle radius in the centres of the size sections \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA)      :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ISN)            :: RADC !< Cutoff radius 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC,ISPC) ::  PFRC !< Aerosol mass fraction for each aerosol type
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISPC,ISN) :: FMASS !< Total aerosol mass concentration with size below the cutoff
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISPC,ISN) :: FMASSD !< Dry aerosol mass concentration with size below the cutoff
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA,ISPC,ISN) :: FMOM3,FMOM3D
      REAL, DIMENSION(:,:,:), ALLOCATABLE :: TPHIS0,TPHI0,WETDN,ALFGR
      REAL, DIMENSION(ISN) :: TPHIC
      INTEGER :: IL, IS, ISD, KX, L
      REAL :: FDPHI, FDPHID, FPHIE, FPHIED, FPHISD, FPHIS, TCUTD, RMOM3, FGR, FGR3I
!
!-----------------------------------------------------------------------
!     * INTEGRATE PLA SIZE DISTRIBUTION OVER GIVEN SUB-SECTIONS.
!
      TPHIC=LOG(RADC/R0)
      RMOM3=3.
      FMASS=0.
      FMASSD=0.
      FMOM3=0.
      FMOM3D=0.
      IF ( ISEC > 0 ) THEN
        ALLOCATE(TPHIS0(ILGA,LEVA,ISEC))
        ALLOCATE(TPHI0(ILGA,LEVA,ISEC))
        ALLOCATE(WETDN(ILGA,LEVA,ISEC))
        ALLOCATE(ALFGR(ILGA,LEVA,ISEC))
!
!       * SECTION BOUNDARIES AND DENSITY FOR WET SIZE DISTRIBUTION.
!
        DO IS=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
          TPHIS0(IL,L,IS)=PHIS0(IL,L,IS)
          TPHI0(IL,L,IS)=PHI0(IL,L,IS)
          WETDN(IL,L,IS)=DRYDN(IL,L,IS)
          ALFGR(IL,L,IS)=0.
          IF ( PNUM(IL,L,IS) > YTINY .AND. PMAS(IL,L,IS) > YTINY &
                             .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
            FGR=WETRC(IL,L,IS)/DRYRC(IS)
            ALFGR(IL,L,IS)=LOG(FGR)
            TPHIS0(IL,L,IS)=TPHIS0(IL,L,IS)+ALFGR(IL,L,IS)
            TPHI0(IL,L,IS)=TPHI0(IL,L,IS)+ALFGR(IL,L,IS)
            FGR3I=1./FGR**3
            WETDN(IL,L,IS)=DNH2O*(1.-FGR3I)+DRYDN(IL,L,IS)*FGR3I
          ENDIF
        ENDDO
        ENDDO
        ENDDO
!
!       * INTEGRATE DRY MASS SIZE DISTRIBUTION BETWEEN SMALLEST
!       * AVAILABLE PARTICLE RADIUS AND DRY CUTOFF SIZE.
!
        DO ISD=1,ISN
        DO KX=1,ISPC
        DO IS=1,ISEC
        DO L=1,LEVA
        DO IL=1,ILGA
          FPHIS=TPHIS0(IL,L,IS)
          FPHISD=PHIS0(IL,L,IS)
!
!         * THIS ASSUMES THAT THE AIR IN THE INSTRUMENT INLET IS 
!         * NOT PREHEATED AND PARTICLES ARE COLLECTED AT SPECIFIED
!         * RELATIVE HUMDITY. FILTER SAMPLES ARE SUBJECT TO
!         * TO GRAVITMETRIC ANALYSIS AT THE SAME RELATIVE HUMDIITY
!         * (I.E. AEROSOL WATER CONTENT IS INCLUDED).
!
          IF ( TPHIC(ISD) >= FPHIS ) THEN
            FPHIE=MIN(TPHIS0(IL,L,IS)+DPHI0(IL,L,IS), &
                       TPHIC(ISD))
            FDPHI=MAX(FPHIE-FPHIS,0.)
            IF ( ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
              FMOM3(IL,L,KX,ISD)=FMOM3(IL,L,KX,ISD) &
                      +YCNST*WETDN(IL,L,IS)*PN0(IL,L,IS) &
                      *SDINTB(TPHI0(IL,L,IS),PSI(IL,L,IS), &
                              RMOM3,FPHIS,FDPHI)*PFRC(IL,L,IS,KX)
            ENDIF
          ENDIF
!
!         * THIS ASSUMES THAT THE AIR IN THE INSTRUMENT INLET IS 
!         * PREHEATED SO THAT ONLY DRY PARTICLES ARE SAMPLED.
!
          IF ( TPHIC(ISD) >= FPHISD ) THEN
            FPHIED=MIN(PHIS0(IL,L,IS)+DPHI0(IL,L,IS), &
                       TPHIC(ISD))
            FDPHID=MAX(FPHIED-FPHISD,0.)
            IF ( ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
              FMOM3D(IL,L,KX,ISD)=FMOM3D(IL,L,KX,ISD) &
                      +YCNST*DRYDN(IL,L,IS)*PN0(IL,L,IS) &
                      *SDINTB(PHI0(IL,L,IS),PSI(IL,L,IS), &
                              RMOM3,FPHISD,FDPHID)*PFRC(IL,L,IS,KX)
            ENDIF
          ENDIF
!
!         * THIS ASSUMES THAT THE AIR IN THE INSTRUMENT INLET IS 
!         * NOT PREHEATED AND PARTICLES ARE COLLECTED AT SPECIFIED
!         * RELATIVE HUMDITY. FILTER SAMPLES ARE SUBJECT TO
!         * TO GRAVITMETRIC ANALYSIS IN A DRY LABORATORY.
!
!          IF ( TPHIC(ISD) >= FPHIS ) THEN
!            TCUTD=TPHIC(ISD)-ALFGR(IL,L,IS)
!            FPHIED=MIN(PHIS0(IL,L,IS)+DPHI0(IL,L,IS), &
!                       TCUTD)
!            FDPHID=MAX(FPHIED-FPHISD,0.)
!            IF ( ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
!              FMOM3(IL,L,KX,ISD)=FMOM3(IL,L,KX,ISD) &
!                      +YCNST*DRYDN(IL,L,IS)*PN0(IL,L,IS) &
!                      *SDINTB(PHI0(IL,L,IS),PSI(IL,L,IS), &
!                              RMOM3,FPHISD,FDPHID)*PFRC(IL,L,IS,KX)
!            ENDIF
!          ENDIF
        ENDDO
        ENDDO
        ENDDO
        ENDDO
        ENDDO
        DEALLOCATE(TPHIS0)
        DEALLOCATE(TPHI0)
        DEALLOCATE(WETDN)
        DEALLOCATE(ALFGR)
      ENDIF
!
!     * CONVERT FROM MASS MIXING RATIO TO CONCENTRATION.
!
      DO IS=1,ISN
        DO KX=1,ISPC
          FMASS(:,:,KX,IS)=FMOM3(:,:,KX,IS)*RHOA
          FMASSD(:,:,KX,IS)=FMOM3D(:,:,KX,IS)*RHOA
        ENDDO
      ENDDO
!
      END SUBROUTINE INTSDPM
