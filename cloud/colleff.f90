!>\file 
!>\brief Collection efficiencies for number and mass. 
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------

      SUBROUTINE COLLEFF (PNCEF,PMCEF,ANUM,AMAS,PN0,PHI0, &
                          PSI,PHIS0,DPHI0,WETRC,DRYRC,DRYDN, &
                          ILGA,LEVA,ISEC)
      USE SDPARM, ONLY : DNH2O,R0,YNA,YTINY
      USE SDCODE, ONLY : SDINT,SDINT0,SDINTB,SDINTB0 
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: ANUM !< Number 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: AMAS !< Mass
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0  !< 1st PLA size distribution parameter (\f$n_{0,i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI  !< 2nd pla size distribution parameter (\f$\psi_{i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRC !< Radius for total (wet), externally mixed aerosol particles \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHI0 !< Section width 
      REAL, INTENT(IN), DIMENSION(ISEC) :: DRYRC !< Dry particle radius in the centres of the size sections \f$[m]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: PNCEF !< Collection efficiencies for number
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: PMCEF !< Collection efficiencies for mass.
!
!     INTERNAL WORK VARIABLES
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: AM0,AM3,AM0N,AM3N, &
                                             PHI0W,PHIS0W,WETDN
      REAL :: PHIS, PHIE, PSIT, PHI0T, PHILI, PHIHI, RCUTL, & 
              AM0T1, AM0T2, AM0T3, AM3T1, AM3T2, AM3T3, DPHIT1, DPHIT2, DPHIT3, &
              TMOM, RMOM, RCUTH, PHIL, PHIH, FGR, ALFGR, FGR3I, SLOPE, OFFS
      INTEGER :: IL, L, IS
!
!---------------------------------------------------------------------
!     * ALLOCATE MEMORY.
!
      ALLOCATE(PHI0W (ILGA,LEVA,ISEC))
      ALLOCATE(PHIS0W(ILGA,LEVA,ISEC))
      ALLOCATE(WETDN (ILGA,LEVA,ISEC))
      ALLOCATE(AM0   (ILGA,LEVA,ISEC))
      ALLOCATE(AM3   (ILGA,LEVA,ISEC))
      ALLOCATE(AM0N  (ILGA,LEVA,ISEC))
      ALLOCATE(AM3N  (ILGA,LEVA,ISEC))
!
!---------------------------------------------------------------------
!     * HYGROSCOPIC GROWTH EFFECTS ON RADIUS AND PARTICLE DENSITY.
!
      PHI0W =PHI0
      PHIS0W=PHIS0
      WETDN=DRYDN
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY .AND. AMAS(IL,L,IS) > YTINY ) THEN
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
!
!---------------------------------------------------------------------
!     * SIZE-DEPENDENT COLLECTION EFFICIENCY. FOR RADIUS SMALLER THAN
!     * THE LOW CUTOFF (RCUTL) AND LARGER THAN THE HIGH CUTOFF (RCUTH),
!     * A COLLECTION EFFICIENCY OF UNITY IS ASSUMED. BETWEEN THE CUTOFFS,
!     * A POWER LAW IS APPLIED (OFFS*R**SLOPE).
!
      SLOPE=-1.
      OFFS=5.E-11
      RCUTL=1./OFFS**(1./SLOPE)
      RCUTH=2.E-06
      PHIL=LOG(RCUTL/R0)
      PHIH=LOG(RCUTH/R0)
!
!---------------------------------------------------------------------
!     * INTEGRATION OVER WET SIZE DISTRIBUTION.
!
      AM0=SDINT0(PHI0W,PSI,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=3.
      AM3=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY .AND. AMAS(IL,L,IS) > YTINY ) THEN
          PHIS=PHIS0W(IL,L,IS)
          PHIE=PHIS+DPHI0(IL,L,IS)
          PSIT=PSI(IL,L,IS)
          PHI0T=PHI0W(IL,L,IS)
          PHILI=MAX(PHIS,MIN(PHIL,PHIE))
          PHIHI=MIN(PHIE,MAX(PHIH,PHIS))
          DPHIT1=PHILI-PHIS
          AM0T1=SDINTB0(PHI0T,PSIT,PHIS,DPHIT1)
          AM3T1=SDINTB (PHI0T,PSIT,RMOM,PHIS,DPHIT1)
          DPHIT2=PHIHI-PHILI
          AM0T2=OFFS*SDINTB(PHI0T,PSIT,SLOPE,PHILI,DPHIT2)
          TMOM=RMOM+SLOPE
          AM3T2=OFFS*SDINTB(PHI0T,PSIT,TMOM,PHILI,DPHIT2)
          DPHIT3=PHIE-PHIHI
          AM0T3=SDINTB0(PHI0T,PSIT,PHIHI,DPHIT3)
          AM3T3=SDINTB (PHI0T,PSIT,RMOM,PHIHI,DPHIT3)
          AM0N(IL,L,IS)=AM0T1+AM0T2+AM0T3
          AM3N(IL,L,IS)=AM3T1+AM3T2+AM3T3
        ELSE
          AM0N(IL,L,IS)=0.
          AM3N(IL,L,IS)=0.
        ENDIF
      ENDDO
      ENDDO
      ENDDO
!
!     * COLLECTION EFFICIENCIES FOR NUMBER AND MASS.
!
      WHERE ( AM0 > YTINY .AND. AM3 > YTINY .AND. ABS(PSI-YNA) > YTINY )
        PNCEF=AM0N/AM0
        PMCEF=AM3N/AM3
      ELSEWHERE
        PNCEF=1.
        PMCEF=1.
      ENDWHERE
!
!---------------------------------------------------------------------
!     * DEALLOCATE MEMORY.
!
      DEALLOCATE(PHIS0W)
      DEALLOCATE(PHI0W )
      DEALLOCATE(WETDN )
      DEALLOCATE(AM0   )
      DEALLOCATE(AM3   )
      DEALLOCATE(AM0N  )
      DEALLOCATE(AM3N  )
!
      END SUBROUTINE COLLEFF
