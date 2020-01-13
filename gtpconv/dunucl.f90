!>    \file 
!>    \brief Dunne's parameterization of nucleation
!>
!>    @author K. von Salzen
!
      SUBROUTINE DUNUCL(GNUCL,H2SO4,SXP,ADU,CNH3N,CNH3CH,RKBN,RKBCH,RKTN, &
                        RKTCH,DUALFA,PRION,SCLNCL,ACND,DFSO4,TICGR1,TICGR2, &
                        TIDRYR,YSCALE,YM3TOCM3,YSDUNNE,PDIAM,PMASS,DT, &
                        ILGA,LEVA)
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     IT IS ASSUMED THAT SUFFICIENT AMMONIA
!     IS AVAILABLE TO FORM (NH4)2S04 PARTICLES ONCE THE PARTICLES
!     ARE PRODUCED BY NUCLEATION. ALTHOUGH THE PARTICLES INTIALLY
!     CONTAIN WATER THEY ARE INJECTED AS DRY PARTICLES AT THE LOWER
!     BOUNDARY OF THE SIZE SPECTRUM.
!
!     HISTORY:
!     --------
!     * DEC 11/200X - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDPHYS
      USE FPDEF
!
      IMPLICIT NONE
!
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: GNUCL !< Nucleation coefficient
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: SXP !< Nucleation coefficient
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: H2SO4 !< Sulphuric acid concentration
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: ACND 
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: DFSO4 !< Diffusivity of H2SO4
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: CNH3N !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: CNH3CH !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: RKBN !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: RKBCH !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: RKTN !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: RKTCH !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: DUALFA !< Ion-ion recombination rate (Brasseur and Chattel
                                                            !< \cite Brasseur1983)
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: PRION !< Ion production rate \f$[ion\:pairs/cm^3/sec]\f$)
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: SCLNCL !< Nucleation rate scaling parameter
      REAL, INTENT(IN), DIMENSION(20) :: ADU !< Nucleation parameters
      REAL, DIMENSION(ILGA,LEVA,ISINTSO4) :: TICGR1 !< Growth rate 
      REAL, DIMENSION(ILGA,LEVA,ISINTSO4) :: TICGR2 !< Growth rate
      REAL, DIMENSION(ISINTSO4+1) :: TIDRYR !< Temporary aerosol field for dry particle sizes for internally 
                                            !< mixed aerosol type.
      REAL, INTENT(IN) :: YSCALE !< Factor for conversion mol->fmol (1.e+15)
      REAL, INTENT(IN) :: YM3TOCM3 !< Factor for conversion m3->cm3 (1.e+15)
      REAL, INTENT(IN) :: YSDUNNE !< Scaling factor (1.e-06)
      REAL, INTENT(IN) :: PDIAM !< Nucleation particle diameter
      REAL, INTENT(IN) :: PMASS !< Nucleation particle mass
      REAL, INTENT(IN) :: DT !< Model time step \f$[s]\f$
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!
!     INTERNAL WORK VARIABLES
!
      REAL(R8), ALLOCATABLE, DIMENSION(:,:) :: H2SO4P,CONDS,GRWTHR, &
                                               ETA,ARG,CGR,CGASC,SCALEF, &
                                               ATERM,SABN,SABI,SATN,SATI, &
                                               SABIC,XD,CION,J1P7BNR, &
                                               J1P7BCHR,J1P7TNR,J1P7TCHR, &
                                               AKINLIM,J1P7R
      REAL, PARAMETER :: YDREF=1.7
      REAL, PARAMETER :: FTUNE=0.01
      LOGICAL, PARAMETER :: KERKU=.TRUE.
      REAL :: FACT
!
!-----------------------------------------------------------------------
!
!     * ALLOCATE WORK ARRAYS.
!
      ALLOCATE(H2SO4P  (ILGA,LEVA))
      ALLOCATE(SCALEF  (ILGA,LEVA))
      ALLOCATE(ATERM   (ILGA,LEVA))
      ALLOCATE(SABN    (ILGA,LEVA))
      ALLOCATE(SABI    (ILGA,LEVA))
      ALLOCATE(SATN    (ILGA,LEVA))
      ALLOCATE(SATI    (ILGA,LEVA))
      ALLOCATE(SABIC   (ILGA,LEVA))
      ALLOCATE(XD      (ILGA,LEVA))
      ALLOCATE(CION    (ILGA,LEVA))
      ALLOCATE(J1P7BNR (ILGA,LEVA))
      ALLOCATE(J1P7BCHR(ILGA,LEVA))
      ALLOCATE(J1P7TNR (ILGA,LEVA))
      ALLOCATE(J1P7TCHR(ILGA,LEVA))
      ALLOCATE(AKINLIM (ILGA,LEVA))
      ALLOCATE(J1P7R   (ILGA,LEVA))
      ALLOCATE(ARG   (ILGA,LEVA))
      IF ( KERKU ) THEN
        ALLOCATE(CONDS (ILGA,LEVA))
        ALLOCATE(GRWTHR(ILGA,LEVA))
        ALLOCATE(CGASC (ILGA,LEVA))
        ALLOCATE(CGR   (ILGA,LEVA))
        ALLOCATE(ETA   (ILGA,LEVA))
      ENDIF
!
!>    Scale sulphuric acid concentration to convert from fmol/m3
!>    to 10e6*molecules/cm3
!
      FACT=(AVO/(YSCALE*YM3TOCM3))*YSDUNNE
      WHERE (H2SO4 > YTINY/FACT)
        H2SO4P=H2SO4*FACT
      ELSEWHERE
        H2SO4P=0.
      ENDWHERE
!
!>    H2SO4-dependent terms in parameterization. BN refers to the binary
!>    neutral rate, BI to the binary ion-induced rate, TN the ternary
!>    neutral rate, and TI the ternary ion-induced rate.
!
      ARG=ADU(1)
      SABN=H2SO4P**ARG
      ARG=ADU(14)
      SABI=H2SO4P**ARG
      ARG=ADU(10)
      SATN=H2SO4P**ARG
      ARG=ADU(20)
      SATI=H2SO4P**ARG
      SABIC=RKBCH
!
!>    Concentration of small negative ions (1/cm3). Losses of ions due
!>    to sticking to particles and depletion via ion-induced nucleation.
!>    Currently assumes steady state ion balance and that organic-H2SO4
!>    nucleation is neutral.
!
      XD=ACND+SABI*SABIC+RKTCH*SATI
      ATERM=XD**2+4.*DUALFA*PRION
      ARG=SQRT(ATERM)
      ARG=(ARG-XD)/2.
      WHERE ( 2+ABS(EXPONENT(ARG) - EXPONENT(DUALFA)) &
           < MAXEXPONENT(ARG) .AND. DUALFA/=0. )
        CION=ARG/DUALFA
      ELSEWHERE
        WHERE ( 2+ABS(EXPONENT(PRION) - EXPONENT(XD)) &
             < MAXEXPONENT(PRION) .AND. XD/=0. ) 
          CION=PRION/XD
        ELSEWHERE
          CION=PRION*DT
        ENDWHERE
      ENDWHERE
!
!>    Nucleation rates for each process.
!
      J1P7BNR =RKBN*SABN
      J1P7BCHR=CION*SABI*SABIC
      J1P7TNR =RKTN*SATN
      J1P7TCHR=RKTCH*CION*SATI
!
!>    Kinetic limit for ternary neutral nucleation, which can in
!>    principle be exceeded at very high NH3 concentrations.
!
      WHERE ( H2SO4P > YTINY )
        AKINLIM=(49.19*H2SO4P**2.016)/(1.+3.126*H2SO4P**(-3.594))
      ELSEWHERE
        AKINLIM=0.
      ENDWHERE
      WHERE (J1P7TNR > AKINLIM)
        J1P7TNR=AKINLIM
      ENDWHERE
      WHERE (J1P7TCHR > AKINLIM)
        J1P7TCHR=AKINLIM
      ENDWHERE
!
!>    Sum of all nucleation rates (particles/cm3/sec).
!
      J1P7R=J1P7BNR+J1P7BCHR+J1P7TNR+J1P7TCHR
      ATERM=ADU(1)*J1P7BNR+ADU(14)*J1P7BCHR+ADU(10)*J1P7TNR+ &
            ADU(20)*J1P7TCHR
      SXP=ATERM/MAX(J1P7R,YTINY)
!
!>    H2SO4 depletion rate in mol/m3/sec.
!
      GNUCL=-PMASS*J1P7R*YM3TOCM3/WAMSUL
      GNUCL=SCLNCL*GNUCL
!
!-----------------------------------------------------------------------
!>    Parameterization to calculate nucleation rate at size of the
!>    smallest particles in the simulated size distribution, for a
!>    parameterized nucleation rate at a particle diameter of YDREF
!>    (in nanometres).
!
      IF ( KERKU ) THEN
!
!>      Condensation sink (1/m2).
!
        CONDS=ACND/(4.*YPI*DFSO4)
!
!>      Nuclei growth rate (nm/hour), from product of particle growth
!>      factor (m5/kg/sec) and condensable gas concentration (H2SO4+2*NH3,
!>      kg/m3), divided by particle radius (m), and final unit scaling.
!
        CGR=(TICGR1(:,:,1)+TICGR2(:,:,1)*TIDRYR(1))
        CGASC=H2SO4*WAMSUL/YSCALE
        GRWTHR=CGR/TIDRYR(1)*CGASC
        GRWTHR=GRWTHR*1.E+09*3600.
!
!>      ETA parameter and nucleation rate scaling factor according to
!>      Kerminen and Kulmala (2002) \cite Kerminen2002.
!
        WHERE ( 2+ABS(EXPONENT(0.23*CONDS) - EXPONENT(GRWTHR) ) &
             < MAXEXPONENT(0.23*CONDS) .AND. GRWTHR/=0. )
          ETA=(0.23*CONDS)/GRWTHR
        ELSEWHERE
          ETA=1.
        ENDWHERE
        ARG=(1._R8/PDIAM - 1._R8/YDREF)*ETA
        ARG=MAX(-10.,MIN(ARG,10.))
        SCALEF=EXP(ARG)
      ELSE
        SCALEF=0.001
      ENDIF
      GNUCL=GNUCL*SCALEF
!
!>    Scale H2SO4 depletion rate to convert from mol/m3/sec to fmol/m3/sec.
!
      GNUCL=GNUCL*YSCALE*FTUNE
!
!     * DEALLOCATE WORK ARRAYS.
!
      DEALLOCATE(H2SO4P)
      DEALLOCATE(SCALEF)
      DEALLOCATE(ATERM)
      DEALLOCATE(SABN)
      DEALLOCATE(SABI)
      DEALLOCATE(SATN)
      DEALLOCATE(SATI)
      DEALLOCATE(SABIC)
      DEALLOCATE(XD)
      DEALLOCATE(CION)
      DEALLOCATE(J1P7BNR)
      DEALLOCATE(J1P7BCHR)
      DEALLOCATE(J1P7TNR)
      DEALLOCATE(J1P7TCHR)
      DEALLOCATE(AKINLIM)
      DEALLOCATE(J1P7R)
      DEALLOCATE(ARG)
      IF ( KERKU ) THEN
        DEALLOCATE(CONDS)
        DEALLOCATE(GRWTHR)
        DEALLOCATE(CGASC)
        DEALLOCATE(CGR)
        DEALLOCATE(ETA)
      ENDIF
!
      END SUBROUTINE DUNUCL
!
!>    \file
!>    It is assumed that sufficient ammonia
!>    is available to form (NH4)2SO4 particles once the particles
!>    are produced by nucleation. Although the particles intially
!>    contain water they are injected as dry particles at the lower
!>    boundary of the size spectrum.
