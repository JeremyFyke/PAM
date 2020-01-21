!>    \file
!> 
!>    \brief
!>    Purpose: Gas-to-particle conversion for sea salt.
!> 
!>    \author
!>    K. von Salzen
!>
!>    \details PRIMARY INPUT/OUTPUT VARIABLES (ARGUMENT LIST):
!>    |In/Out | Name   | Details                                                  |
!>    |:------|:-------|:---------------------------------------------------------| 
!>    | O     | DSO4DT |  GAS-PHASE SULPHURIC ACID (H2SO4) TENDENCY (KG/KG/SEC)|
!>    | O     | DSOADT |  GAS-PHASE SOA AEROSOL PRRECURSOR (SOAP) TENDENCY (KG/KG/SEC)|
!>    | O     | CNDO   |  SOA PRECURSOR GAS CONDENSATION RATE (KG/KG/SEC)|
!>    | O     | CNDS   |  (NH4)2SO4 CONDENSATION RATE (KG/KG/SEC)|
!>    | I     | DT     |  TIME STEP (SEC)|
!>    | I     | H2SO4I |  INITIAL H2SO4 MIXING RATIO (KG/KG)|
!>    | I     | ILGA   |  NUMBER OF GRID POINTS IN HORIZONTAL DIRECTION|
!>    | I     | LEVA   |  NUMBER OF GRID POINTA IN VERTICAL DIRECTION|
!>    | I     | OGPR   |  GAS-PHASE PRODUCTION RATE OF SOA PRECURSOR GASES (KG/KG/SEC)|
!>    | I     | PEDDN  |  DENSITY OF DRY AEROSOL PARTICLE (KG/M3), EXT. MIXTURE|
!>    | I     | PEN0   |  1ST PLA SIZE DISTRIBUTION PARAMETER (AMPLITUDE), EXT. MIXTURE|
!>    | I     | PENUM  |  AEROSOL NUMBER CONCENTRATION (1/KG), EXT. MIXTURE|
!>    | I     | PEPHI0 |  3RD PLA SIZE DISTRIBUTION PARAMETER (MODE SIZE), EXT. MIXTURE|
!>    | I     | PEPSI  |  2ND PLA SIZE DISTRIBUTION PARAMETER (WIDTH), EXT. MIXTURE|
!>    | I     | PEWETRC|  TOTAL/WET PARICLE RADIUS (M), EXT. MIXTURE|
!>    | I     | RHOA   |  AIR DENSITY (KG/M3)|
!>    | I     | SGPR   |  GAS-PHASE PRODUCTION RATE OF H2SO4 (KG/KG/SEC)|
!>    | I     | SOAPI  |  INITIAL SOA PRECURSOR GAS MIXING RATIO (KG/KG)|
!>    | I     | T      |  AIR TEMPERATURE (K)|
!>
!>    SECONDARY INPUT/OUTPUT VARIABLES (VIA MODULES AND COMMON BLOCKS):
!>    |In/Out | Name                  | Details                                                  |
!>    |:------|:----------------------|:---------------------------------------------------------|
!>    | I     | AEXTF%TP(:)%DRYRC(:)  | DRY PARTICLE RADIUS IN SECTION CENTRE (M), EXT. MIXTURE|
!>    | I     | AEXTF%TP(:)%DRYR(:)%VL| LOWER DRY PARTICLE RADIUS FOR EACH SECTION (M), EXT. MIXTURE|
!>    | I     | AEXTF%TP(:)%DRYR(:)%VR| UPPER DRY PARTICLE RADIUS FOR EACH SECTION (M), EXT. MIXTURE|
!>    | I     | IEXSS                 | AEROSOL TRACER INDEX FOR SEA SALT EXT. MIXTURE|
!>    | I     | ISAEXT                | NUMBER OF AEROSOL TRACERS, EXT. MIXTURE|
!>    | I     | ISEXTSS               | NUMBER OF SECTIONS FOR SEA SALT AEROSOL, EXT. MIXTURE|
!>    | I     | KEXTSS                | SPECIES INDEX FOR SEA SALT AEROSOL, EXT. MIXTURE|
!>    | I     | PEDPHIS               | SECTION WIDTH, EXT. MIXTURE|
!>    | I     | PEPHISS               | LOWER DRY PARTICLE SIZE (=LOG(R/R0)), EXT. MIXTURE|
!>    | I     | YLARGE                | LARGE NUMBER|
!>    | I     | YSEC                  | SECURITY PARAMETER FOR ADJUSTMENT OF TIMESTEP|
!>    | I     | YSMALL                | SMALL NUMBER|
!>    | I     | YTINY                 | SMALLEST VALID NUMBER|
!
!-----------------------------------------------------------------------
!
       SUBROUTINE GTSS (DSO4DT,DSOADT,PEDDN,PEN0,PENUM,PEPHI0,PEPSI, &
                       PEWETRC,T,RHOA,H2SO4I,SOAPI,SGPR,OGPR,DT, &
                       ILGA,LEVA,CNDS,CNDO)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * OCT  1/2017 - K.VONSALZEN   NEW, BASED ON GTSOA
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE FPDEF
!
      IMPLICIT NONE
!
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: DSO4DT !< Gas-phase sulphuric acid (H2SO4) tendency \f$[kg/kg/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: DSOADT !< Gas-phase soa aerosol prrecursor (SOAP) tendency \f$[kg/kg/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: CNDO   !< SOA precursor gas condensation rate \f$[kg/kg/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: CNDS   !< (NH4)2SO4 condensation rate \f$[kg/kg/sec]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: SGPR    !< Gas-phase production rate of H2SO4 \f$[kg/kg/sec]\fi$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: OGPR    !< Gas-phase production rate of SOA precursor gases \f$[kg/kg/sec]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: T       !< Air temperature \f$ [K]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA    !< Air density \f$[kg/m3]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: H2SO4I  !< Initial H2SO4 mixing ratio \f$[kg/kg]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: SOAPI   !< Initial SOA precursor mixing ratio \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDDN !< (Dry) density for externally mixed aerosol particles 
                                                             !< \f$[kg/m^3]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0  !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
                                                             !< amplitude) ext. mixture 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed
                                                             !< aerosol \f$[1/kg]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0!< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
                                                             !< width), ext. mixture 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
                                                             !< mode size) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEWETRC !< Total/wet paricle radius \f$[m]\f$, ext. mixture
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!      
!     INTERNAL WORK VARIABLES
!
      REAL(R8), ALLOCATABLE, DIMENSION(:,:,:) :: TECNDGP,TECT1,TECT2
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: &
                                    TEWETRC,TEDDN,TECGR1,TECGR2,TEN0, &
                                    TEPHI0,TEPSI,TEDPHIT,TEPHIST, &
                                    TEDCCS,TEDCCO
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: &
                                    TEN
      REAL(R8), ALLOCATABLE, DIMENSION(:,:) :: DFSO4,DBL1,DBL2,ACND
      REAL, ALLOCATABLE, DIMENSION(:,:) :: &
                                    PLFN,CNDMS,CNDMSX,TERMX,TERM1,TERM2, &
                                    FRP,PLAM,PERTC,EXPT,SADTS,SADTO, &
                                    CTMPS,CTMPO,CNDMO,CNDMOX
      REAL, ALLOCATABLE, DIMENSION(:) :: &
                                    TEDRYR,TEDRYRC
      REAL :: DT, WRAT
      INTEGER :: IS
!
!-----------------------------------------------------------------------
!     * ALLOCATE MEMORY FOR LOCAL FIELDS.
!
      IF ( ISEXTSS > 0 ) THEN
        ALLOCATE(TEWETRC(ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEN    (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEDDN  (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEN0   (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEPHI0 (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEPSI  (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TECT1  (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TECT2  (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TECGR1 (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TECGR2 (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TECNDGP(ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEDCCO (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEDCCS (ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEDPHIT(ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEPHIST(ILGA,LEVA,ISEXTSS))
        ALLOCATE(TEDRYR (ISEXTSS+1))
        ALLOCATE(TEDRYRC(ISEXTSS))
      ENDIF
      ALLOCATE(CTMPO  (ILGA,LEVA))
      ALLOCATE(CTMPS  (ILGA,LEVA))
      ALLOCATE(ACND   (ILGA,LEVA))
      ALLOCATE(PLFN   (ILGA,LEVA))
      ALLOCATE(CNDMS  (ILGA,LEVA))
      ALLOCATE(CNDMSX (ILGA,LEVA))
      ALLOCATE(CNDMO  (ILGA,LEVA))
      ALLOCATE(CNDMOX (ILGA,LEVA))
      ALLOCATE(TERMX  (ILGA,LEVA))
      ALLOCATE(TERM1  (ILGA,LEVA))
      ALLOCATE(TERM2  (ILGA,LEVA))
      ALLOCATE(DFSO4  (ILGA,LEVA))
      ALLOCATE(FRP    (ILGA,LEVA))
      ALLOCATE(PLAM   (ILGA,LEVA))
      ALLOCATE(PERTC  (ILGA,LEVA))
      ALLOCATE(EXPT   (ILGA,LEVA))
      ALLOCATE(SADTO  (ILGA,LEVA))
      ALLOCATE(SADTS  (ILGA,LEVA))
      ALLOCATE(DBL1   (ILGA,LEVA))
      ALLOCATE(DBL2   (ILGA,LEVA))
!
!>    Temporary aerosol fields for sea salt aerosol for dry
!>    and wet particle sizes for externally mixed aerosol type.
!
      IF ( KEXTSS > 0 ) THEN
        DO IS=1,ISEXTSS
          TEWETRC(:,:,IS)=PEWETRC(:,:,IEXSS(IS))
          TEN    (:,:,IS)=PENUM  (:,:,IEXSS(IS))
          TEDDN  (:,:,IS)=PEDDN  (:,:,IEXSS(IS))
          TEN0   (:,:,IS)=PEN0   (:,:,IEXSS(IS))
          TEPHI0 (:,:,IS)=PEPHI0 (:,:,IEXSS(IS))
          TEPSI  (:,:,IS)=PEPSI  (:,:,IEXSS(IS))
          TEDPHIT(:,:,IS)=PEDPHIS(IEXSS(IS))
          TEPHIST(:,:,IS)=PEPHISS(IEXSS(IS))
          TEDRYRC(IS)=AEXTF%TP(KEXTSS)%DRYRC(IS)
          TEDRYR(IS)=AEXTF%TP(KEXTSS)%DRYR(IS)%VL
        ENDDO
        TEDRYR(ISEXTSS+1)=AEXTF%TP(KEXTSS)%DRYR(ISEXTSS)%VR
      ENDIF
!
!-----------------------------------------------------------------------
!>    Diffusivity of H2SO4, mean free path, and rate coefficients
!>    for condensation of gases onto pre-existing aerosol
!>    (CNDGP, in 1/s).
!
      TERM1=SQRT(T)
      TERM1=TERM1*T
      DFSO4 = 2.150E-09_R8*TERM1
      DBL1=1.62864E-25/T
      DBL2=SQRT(DBL1)
      FRP = 3.372999311E+11_R8*DFSO4*DBL2
      WRAT=WAMSUL/WH2SO4
      ACND=0.
      IF ( ISEXTSS > 0 ) THEN
        CALL GRWTRM(TECNDGP,TECGR1,TECGR2,TECT1,TECT2,TEN0,TEN,TEWETRC, &
                    TEDRYRC,TEDRYR,TEDDN,TEPHI0,TEPSI,TEPHIST,TEDPHIT, &
                    FRP,DFSO4,WRAT,RHOA,LEVA,ILGA,ISEXTSS)
        ACND=ACND+SUM(TECNDGP,DIM=3)
      ENDIF
!
!-----------------------------------------------------------------------
!>    Parameters for time-evolution of gas concentrations
!>    to equilibrium solution (CTMP).
!
      CTMPS=SGPR/MAX(ACND,YTINY)
      CTMPO=OGPR/MAX(ACND,YTINY)
      PLAM=ACND
      DBL1=-PLAM*DT
      DBL2=EXP(DBL1)
      EXPT=DBL2
!
!>    Time-integrated H2SO4 concentration (SADTS).
!
      PERTC=H2SO4I-CTMPS
      TERM2=PERTC*(EXPT-1.)
      WHERE ( 2+ABS(EXPONENT(TERM2) - EXPONENT(PLAM)) &
           < MAXEXPONENT(TERM2) .AND. PLAM/=0. )
        PLFN=TERM2/PLAM
        SADTS=CTMPS*DT-PLFN
      ELSEWHERE
        SADTS=H2SO4I*DT+.5*SGPR*DT**2
      ENDWHERE
      SADTS=MAX(SADTS,0.)
!
!>    Time-integrated soa concentration (SADTO).
!
      PERTC=SOAPI-CTMPO
      TERM2=PERTC*(EXPT-1.)
      WHERE ( 2+ABS(EXPONENT(TERM2) - EXPONENT(PLAM)) &
           < MAXEXPONENT(TERM2) .AND. PLAM/=0. )
        PLFN=TERM2/PLAM
        SADTO=CTMPO*DT-PLFN
      ELSEWHERE
        SADTO=SOAPI*DT+.5*OGPR*DT**2
      ENDWHERE
      SADTO=MAX(SADTO,0.)
!
!-----------------------------------------------------------------------
!>    Change in gas concentration from condensation.
!
      IF ( ISEXTSS > 0 ) THEN
        DO IS=1,ISEXTSS
          TEDCCS(:,:,IS)=-TECNDGP(:,:,IS)*SADTS(:,:)/RHOA(:,:)
          TEDCCO(:,:,IS)=-TECNDGP(:,:,IS)*SADTO(:,:)/RHOA(:,:)
        ENDDO
      ENDIF
!
!>    Diagnose condensation rates.
!
      CNDS=0.
      CNDMS=0.
      IF ( ISEXTSS > 0 ) THEN
        TERMX=SUM(TEDCCS,DIM=3)
        CNDMS=CNDMS+TERMX
        CNDS=CNDS-TERMX/DT
      ENDIF
      CNDO=0.
      CNDMO=0.
      IF ( ISEXTSS > 0 ) THEN
        TERMX=SUM(TEDCCO,DIM=3)
        CNDMO=CNDMO+TERMX
        CNDO=CNDO-TERMX/DT
      ENDIF
!
!>    Adjust condensation rates to make sure that truncation errors
!>    in calculations of condensation rates do not lead to any
!>    negative gas concentrations.
!
      CNDMSX=-H2SO4I-SGPR*DT
      WHERE ( CNDMS < CNDMSX .AND. 2+ABS(EXPONENT(CNDMSX) - EXPONENT(CNDMS)) &
           < MAXEXPONENT(CNDMSX) .AND. CNDMS/=0. )
        TERMX=CNDMSX/CNDMS
        CNDMS=CNDMSX
        CNDS=CNDS*TERMX
      ENDWHERE
      CNDMOX=-SOAPI-OGPR*DT
      WHERE ( CNDMO < CNDMOX .AND. 2+ABS(EXPONENT(CNDMOX) - EXPONENT(CNDMO)) &
           < MAXEXPONENT(CNDMOX) .AND. CNDMO/=0. )
        TERMX=CNDMOX/CNDMO
        CNDMO=CNDMOX
        CNDO=CNDO*TERMX
      ENDWHERE
!
!-----------------------------------------------------------------------
!>    Gas tendencies.
!
      DSO4DT=(SGPR*DT+CNDMS)/DT
      DSOADT=(OGPR*DT+CNDMO)/DT
!
!     * DEALLOCATION.
!
      IF ( ISEXTSS > 0 ) THEN
        DEALLOCATE(TEWETRC)
        DEALLOCATE(TEN    )
        DEALLOCATE(TEDDN  )
        DEALLOCATE(TEN0   )
        DEALLOCATE(TEPHI0 )
        DEALLOCATE(TEPSI  )
        DEALLOCATE(TECT1  )
        DEALLOCATE(TECT2  )
        DEALLOCATE(TECGR1 )
        DEALLOCATE(TECGR2 )
        DEALLOCATE(TECNDGP)
        DEALLOCATE(TEDCCO )
        DEALLOCATE(TEDCCS )
        DEALLOCATE(TEDPHIT)
        DEALLOCATE(TEPHIST)
        DEALLOCATE(TEDRYR )
        DEALLOCATE(TEDRYRC)
      ENDIF
      DEALLOCATE(CTMPO  )
      DEALLOCATE(CTMPS  )
      DEALLOCATE(ACND   )
      DEALLOCATE(PLFN   )
      DEALLOCATE(CNDMS  )
      DEALLOCATE(CNDMSX )
      DEALLOCATE(CNDMO  )
      DEALLOCATE(CNDMOX )
      DEALLOCATE(TERMX  )
      DEALLOCATE(TERM1  )
      DEALLOCATE(TERM2  )
      DEALLOCATE(DFSO4  )
      DEALLOCATE(FRP    )
      DEALLOCATE(PLAM   )
      DEALLOCATE(PERTC  )
      DEALLOCATE(EXPT   )
      DEALLOCATE(SADTO  )
      DEALLOCATE(SADTS  )
      DEALLOCATE(DBL1   )
      DEALLOCATE(DBL2   )
!
      END SUBROUTINE GTSS
