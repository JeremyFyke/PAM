!>\file 
!>\brief Gravitational settling velocities for aerosol number and mass
!>       concentrations. 
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE GSPAR(GSVDN,GSVDM,RHOA,VCFL,AMU,AMFP,ANUM,AMAS,PN0, &
                       PHI0,PSI,PHIS0,DPHI0,DRYDN,WETRC, &
                       DRYRC,GRAV,ILGA,LEVA,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * DEC 26/2007 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDCODE
!
      IMPLICIT NONE 
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: GSVDN !< Gravitational settling velocity for aerosol number
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: GSVDM !< Gravitational settling velocity for aerosol mass
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: ANUM !< Number 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: AMAS !< Mass
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0  !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$)     
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRC !< Radius for total (wet), externally mixed aerosol particles \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHI0 !< Section width
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0      
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN) :: GRAV !< Gravtiational accelaration \f$[m/s^2]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VCFL !< Maximum fall velocity according to cfl criterion
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: AMU !< Dynamic viscosity of air
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: AMFP !< Mean free path (K. V. Beard, 1976) \cite Beard1976
      REAL, INTENT(IN), DIMENSION(ISEC) :: DRYRC !< Dry particle radius in the centres of the size sections \f$[m]\f$ 
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA,ISEC) :: AM0,AM1,AM2,AM3,AM4,AM5,PHI0W, &
                                         PHIS0W,ASCM,ASCN,ASC,WETDN
      INTEGER :: IL, IS, L
      REAL :: ALFGR, FGR, FGR3I, APA, APB, RMOM
!
!-----------------------------------------------------------------------
!     * SIZE-RELATED PARAMETERS.
!
      PHI0W =PHI0
      PHIS0W=PHIS0
      WETDN=DRYDN
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY .AND. AMAS(IL,L,IS) > YTINY &
                             .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
          FGR=WETRC(IL,L,IS)/DRYRC(IS)
          ALFGR=LOG(FGR)
          PHI0W (IL,L,IS)=PHI0W (IL,L,IS)+ALFGR
          PHIS0W(IL,L,IS)=PHIS0W(IL,L,IS)+ALFGR
          FGR3I=1./FGR**3
          WETDN(IL,L,IS)=DNH2O*(1.-FGR3I)+DRYDN(IL,L,IS)*FGR3I
        ENDIF
      ENDDO
      ENDDO
      ENDDO
      AM0=SDINT0(PHI0W,PSI,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=1.
      AM1=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=2.
      AM2=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=3.
      AM3=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=4.
      AM4=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=5.
      AM5=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
!
!-----------------------------------------------------------------------
!     * SETTLING VELOCITY.
!
      GSVDM=0.
      GSVDN=0.
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( AM0(IL,L,IS) > YTINY .AND. AM3(IL,L,IS) > YTINY ) THEN
          APA=2.*(WETDN(IL,L,IS)-RHOA(IL,L))*GRAV/(9.*AMU(IL,L))
          APB=APA*AMFP(IL,L) &
             *(1.257+0.4*EXP(-1.1*(2.*WETRC(IL,L,IS))/(2.*AMFP(IL,L))))
          GSVDM(IL,L,IS)= &
                       (APA*AM5(IL,L,IS)+APB*AM4(IL,L,IS))/AM3(IL,L,IS)
          GSVDN(IL,L,IS)= &
                       (APA*AM2(IL,L,IS)+APB*AM1(IL,L,IS))/AM0(IL,L,IS)
        ENDIF
      ENDDO
      ENDDO
      ENDDO
!
!-----------------------------------------------------------------------
!     * ENSURE CFL CRITERION.
!
      ASCM=1.
      ASCN=1.
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( 2+ABS(EXPONENT(VCFL(IL,L)) - EXPONENT(GSVDM(IL,L,IS))) &
            < MAXEXPONENT(VCFL(IL,L)) .AND. GSVDM(IL,L,IS)/=0. ) THEN
          ASCM(IL,L,IS)=VCFL(IL,L)/GSVDM(IL,L,IS)
        END IF
        IF ( 2+ABS(EXPONENT(VCFL(IL,L)) - EXPONENT(GSVDN(IL,L,IS))) &
            < MAXEXPONENT(VCFL(IL,L)) .AND. GSVDN(IL,L,IS)/=0. ) THEN
          ASCN(IL,L,IS)=VCFL(IL,L)/GSVDN(IL,L,IS)
        END IF
      ENDDO
      ENDDO
      ENDDO
      ASC=MIN(1.,ASCM,ASCN)
      GSVDM=GSVDM*ASC
      GSVDN=GSVDN*ASC
!
      END SUBROUTINE GSPAR
