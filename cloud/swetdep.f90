!>\file 
!>\brief Wet deposition of trace gases or aerosols
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------     
      SUBROUTINE SWETDEP(DPXDT,PDCLR,PDCLD,DWR1,DWR2,DWR3, &
                         DWS1,DWS2,DWS3,PXCLR,PXCLD,PHENRY, &
                         PCEF,RHOA,DPA,PMREP,ZMLWC,PFSNOW,PFRAIN, &
                         ZCLF,CLRFR,CLRFS,PFEVAP,PFSUBL,ZCTHR,DT, &
                         ILGA,LEVA,ISEC)
!
      USE SDPHYS, ONLY : GRAV
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      REAL, INTENT(IN) :: DT !< Time step \f$[s]\f$
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA,ISEC) :: PXCLR !< The total aerosol concentration in the clear part of the grid cell \f$[kg/kg]\f$ or \f$[1/kg]\f$ 
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA,ISEC) :: PXCLD !< The total aerosol concentration in the cloudy part of the grid cell \f$[kg/kg]\f$ or \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA,ISEC) :: PHENRY !< The fraction of aerosol that is activated
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA,ISEC) :: PCEF !< Collection efficiency
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: ZMLWC !< Liquid water content in the cloudy part of the grid cell \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: DPA !< Difference in air pressure between bottom and top of grid cell \f$[Pa]\f$
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: PMREP !< Change in cloud liquid water content due to autoconversion and accretion in a model time step \f$[kg/kg/step]\f$
                                                       !< i.e. the sum of all cloud microphysical processes that convert cloud water to rain.
                                                       !< Note that PMREP is multiplied by 2 at the beginning of PAM if the time step in PAM is doubled
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: PFSNOW !< Grid-cell mean snowfall rate \f$[kg/m2/sec]\f$, at bottom of each grid cell
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: PFEVAP !< Fraction of rain that completely evaporates during the model time step in the clear air
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: ZCLF !< Cloud fraction
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: CLRFR !< Rain fraction (i.e. clear-sky part of grid cell that contains rain)
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: PFRAIN !< Grid-cell mean rainfall rate \f$[kg/m2/sec]\f$, at bottom of each grid cell
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: CLRFS !< Snow fraction (i.e. clear-sky part of grid cell that contains snow)
      REAL, INTENT(IN), DIMENSION (ILGA,LEVA) :: PFSUBL !< Fraction of snow that sublimates in a model time step
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DPXDT !< Wet removal tendency
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: PDCLR
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: PDCLD
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DWR1 !< The rate of change in total aerosol concentration due to in-cloud scavenging in water clouds \f$[kg/kg/s]\f$ 
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DWR2 !< The rate of change in total aerosol concentration due to below-cloud scavenging for water clouds \f$[kg/kg/s]\f$ 
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DWR3 !< The rate of change in total aerosol concentration due to rain evaporation \f$[kg/kg/s]\f$
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DWS1 !< The rate of change in total aerosol concentration due to in-cloud scavenging in ice clouds \f$[kg/kg/s]\f$
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DWS2 !< The rate of change in total aerosol concentration due to below-cloud scavenging for ice clouds \f$[kg/kg/s]\f$
      REAL, INTENT(OUT), DIMENSION (ILGA,LEVA,ISEC) :: DWS3 !< The rate of change in total aerosol concentration due to snow sublimation \f$[kg/kg/s]\f$
      REAL, DIMENSION(ILGA,ISEC) :: ZDEPR !< the aerosol wet deposition flux associated with liquid precipitation (rain)
      REAL, DIMENSION(ILGA,ISEC) :: ZDEPS !< the aerosol wet deposition flux associated with solid precipitation (snow)
      REAL, DIMENSION(ILGA,LEVA,ISEC) :: PDEPR
      REAL, DIMENSION(ILGA,LEVA,ISEC) :: PDEPS
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IL, IS, L
      REAL :: ZFTOM
      REAL :: ZBCSCAV !< The fraction of the total aerosol concentration that is removed by below-cloud scavenging in one time step
      REAL :: ZCTHR
      REAL :: ZMTOF
      REAL :: ZICSCAV !< The fraction of the total aerosol concentration that is removed by in-cloud scavenging in one time step
      REAL :: ZEPS !< Fraction of the aerosol concentration in the cloud droplets, i.e. the fraction of activated aerosol
      REAL, PARAMETER :: ZERO=0.
      REAL, PARAMETER :: ONE =1.
      REAL, PARAMETER :: ZMIN=1.E-20
      REAL, PARAMETER :: ZCLRFM=0.05
      REAL, PARAMETER :: ZEP=1.
!
!-----------------------------------------------------------------------
!     * INITIALIZATION.
!
      PDEPS=0.
      PDEPR=0.
      ZDEPR=0.
      ZDEPS=0.
      DPXDT=0.
      PDCLD=0.
      PDCLR=0.
      DWR1=0.
      DWR2=0.
      DWR3=0.
      DWS1=0.
      DWS2=0.
      DWS3=0.
!
!-----------------------------------------------------------------------
!
      DO IS=1,ISEC
      DO L=1,LEVA
!
!     * IN-CLOUD SCAVENGING FOR LIQUID WATER CLOUDS.
!
!     If PMREP (the per time step change in cloud liquid water content due to autoconversion and accretion) is greater than ZMIN,
!     and if ZMLWC (the liquid water content in the cloudy portion of the grid cell) also exceeds ZMIN, then wet deposition is calculated.
!
!     The fraction of aerosol in the cloud droplets that is scavenged is calculated as the ratio of 
!     autoconversion + accretion (PMREP) over the liquid water content (ZMLWC), i.e. ZICSCAV=PMREP(IL,L)/ZMLWC(IL,L).
!
!     The fraction of the aerosol concentration in the cloud droplets, i.e. the fraction of activated aerosol, is calculated 
!     as ZEPS=ZEP*PHENRY(IL,L,IS), where PHENRY is the fraction of the aerosol that is activated and ZEP=1. To get PHENRY, the concentration 
!     of activated aerosol is determined by integration of the aerosol size distribution in the cloudy part 
!     of the grid cell between the critical particle radius and the upper radius bound of the size distribution.
!     This result is then divided by the total aerosol concentration.
!
!     The fraction of the total aerosol concentration that is removed by in-cloud scavenging in one time step is calculated
!     as ZICSCAV=ZEPS*ZICSCAV
!
!     The change in total aerosol concentration is calculated by DWR1(IL,L,IS)=PXCLD(IL,L,IS)*ZICSCAV*ZCLF(IL,L), where PXCLD is the total 
!     aerosol concentration (in the cloudy part of the grid cell) and ZCLF is the cloud fraction (between 0 and 1). Note that DWR1/DT is the 
!     rate of concentration change due to in-cloud scavenging for the entire grid cell (including non-cloudy air). This is calculated at the end 
!     of the subtroutine and saved in the model output.
!
        DO IL=1,ILGA
          IF ( PMREP(IL,L) > ZMIN ) THEN
            IF (ZMLWC(IL,L) > ZMIN) THEN
              ZICSCAV=PMREP(IL,L)/ZMLWC(IL,L)
            ELSE
              ZICSCAV=ZERO
            END IF
            ZICSCAV=MAX(ZERO,MIN(ONE,ZICSCAV))
            ZEPS=ZEP*PHENRY(IL,L,IS)
            ZICSCAV=ZEPS*ZICSCAV
            DWR1(IL,L,IS)=PXCLD(IL,L,IS)*ZICSCAV*ZCLF(IL,L)
            PDEPR(IL,L,IS)=PDEPR(IL,L,IS)+DWR1(IL,L,IS)
            PDCLD(IL,L,IS)=PDCLD(IL,L,IS)+PXCLD(IL,L,IS)*ZICSCAV
          END IF
        ENDDO
!
!       * BELOW CLOUD SCAVENGING FOR ICE AND WATER CLOUDS (SCOTT, 1978).
!
        DO IL=1,ILGA
          IF ( PFSNOW(IL,L) > ZMIN .AND. CLRFS(IL,L) >= ZCLRFM ) THEN
            ZFTOM=DT*GRAV/DPA(IL,L)
            ZBCSCAV=3.7*PCEF(IL,L,IS)*(PFSNOW(IL,L)/CLRFS(IL,L))*ZFTOM &
                   *RHOA(IL,L)
            ZBCSCAV=MAX(ZERO,MIN(ONE,ZBCSCAV))
            DWS2(IL,L,IS)=ZBCSCAV*PXCLR(IL,L,IS)*CLRFS(IL,L)
            PDEPS(IL,L,IS)=PDEPS(IL,L,IS)+DWS2(IL,L,IS)
            IF ( ZCLF(IL,L) < ZCTHR ) THEN
              PDCLR(IL,L,IS)=PDCLR(IL,L,IS)+ZBCSCAV*PXCLR(IL,L,IS) &
                            *CLRFS(IL,L)/(1.-ZCLF(IL,L))
            ENDIF
          END IF
        ENDDO
        DO IL=1,ILGA
          IF ( PFRAIN(IL,L) > ZMIN .AND. CLRFR(IL,L) >= ZCLRFM ) THEN
            ZFTOM=DT*GRAV/DPA(IL,L)
            ZBCSCAV=5.2*PCEF(IL,L,IS)*(PFRAIN(IL,L)/CLRFR(IL,L))*ZFTOM &
                   *RHOA(IL,L)
            ZBCSCAV=MAX(ZERO,MIN(ONE,ZBCSCAV))
            DWR2(IL,L,IS)=ZBCSCAV*PXCLR(IL,L,IS)*CLRFR(IL,L)
            PDEPR(IL,L,IS)=PDEPR(IL,L,IS)+DWR2(IL,L,IS)
            IF ( ZCLF(IL,L) < ZCTHR ) THEN
              PDCLR(IL,L,IS)=PDCLR(IL,L,IS)+ZBCSCAV*PXCLR(IL,L,IS) &
                            *CLRFR(IL,L)/(1.-ZCLF(IL,L))
            ENDIF
          END IF
        ENDDO
        DO IL=1,ILGA
          ZMTOF=DPA(IL,L)/(DT*GRAV)
          ZDEPR(IL,IS)=ZDEPR(IL,IS)+PDEPR(IL,L,IS)*ZMTOF
          ZDEPS(IL,IS)=ZDEPS(IL,IS)+PDEPS(IL,L,IS)*ZMTOF
        ENDDO
!
!       * REEVAPORATION. ONLY COMPLETE EVAPORATION OF PRECIP IN THE
!       * CLEAR-SKY PORTION OF THE GRID CELL THAT IS AFFECTED BY RAIN
!       * WILL CAUSE TRACERS TO BE RELEASED INTO THE ENVIRONMENT 
!       
!       The change in total aerosol concentration is calculated as DWR3(IL,L,IS)=-ZDEPR(IL,IS)*ZFTOM*PFEVAP(IL,L), 
!       where ZDEPR is the preliminary 3D aerosol wet deposition flux associated with liquid precipitation (rain) 
!       before the evaporation of rain, and PFEVAP is the fraction of rain that completely evaporates
!       during the model time step in the clear air. (Note: PFEVAP = (PCP_t - PCP-b)/PCP_t, where PCP_t is the precipitation flux (kg/m2/sec) 
!       at the top of the grid cell and PCP_b the flux at the bottom, and the difference between them is due to evaporation).
!       The 3D aerosol wet deposition flux (ZDEPR) is updated if PFEVAP > 0, i.e. if the rain droplets have completely evaporated.
!
        DO IL=1,ILGA
          ZFTOM=DT*GRAV/DPA(IL,L)
          DWS3(IL,L,IS)=-ZDEPS(IL,IS)*ZFTOM*PFSUBL(IL,L)
          PDEPS(IL,L,IS)=PDEPS(IL,L,IS)+DWS3(IL,L,IS)
          ZDEPS(IL,IS)=ZDEPS(IL,IS)*(1.-PFSUBL(IL,L))
          IF ( ZCLF(IL,L) < ZCTHR ) THEN
            PDCLR(IL,L,IS)=PDCLR(IL,L,IS) &
                       -ZDEPS(IL,IS)*ZFTOM*PFSUBL(IL,L)/(1.-ZCLF(IL,L))
          ENDIF
        ENDDO
        DO IL=1,ILGA
          ZFTOM=DT*GRAV/DPA(IL,L)
          DWR3(IL,L,IS)=-ZDEPR(IL,IS)*ZFTOM*PFEVAP(IL,L)
          PDEPR(IL,L,IS)=PDEPR(IL,L,IS)+DWR3(IL,L,IS)
          ZDEPR(IL,IS)=ZDEPR(IL,IS)*(1.-PFEVAP(IL,L))
          IF ( ZCLF(IL,L) < ZCTHR ) THEN
            PDCLR(IL,L,IS)=PDCLR(IL,L,IS) &
                       -ZDEPR(IL,IS)*ZFTOM*PFEVAP(IL,L)/(1.-ZCLF(IL,L))
          ENDIF
        ENDDO
!
!       * DIAGNOSE TENDENCIES AND CONCENTRATIONS.
!       Note: DWR[1-3]/DT or DWS[1-3]/DT are the rates of concentration change 
!       for the entire grid cell including non-cloudy air
!
        DO IL=1,ILGA
          DPXDT(IL,L,IS)=-(PDEPR(IL,L,IS)+PDEPS(IL,L,IS))/DT
          DWR1(IL,L,IS)=-DWR1(IL,L,IS)/DT
          DWR2(IL,L,IS)=-DWR2(IL,L,IS)/DT
          DWR3(IL,L,IS)=-DWR3(IL,L,IS)/DT
          DWS1(IL,L,IS)=-DWS1(IL,L,IS)/DT
          DWS2(IL,L,IS)=-DWS2(IL,L,IS)/DT
          DWS3(IL,L,IS)=-DWS3(IL,L,IS)/DT
!
          PDCLR(IL,L,IS)=MIN(PDCLR(IL,L,IS),PXCLR(IL,L,IS))
          PDCLD(IL,L,IS)=MIN(PDCLD(IL,L,IS),PXCLD(IL,L,IS))
        ENDDO
      ENDDO
      ENDDO
!
      END SUBROUTINE SWETDEP
