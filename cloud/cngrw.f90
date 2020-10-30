!>\file 
!>\brief Wet particle size from application of Koehler theory and
!>       condensational growth/evaporation based on scaled version
!>       of the growth equation.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE CNGRW(SV,QRV,RS,QRC,TEMP,CEWMASS,CERC,CESC,CEWETRB, &
                       CETSCL,CIWMASS,CIRC,CISC,CIWETRB,CITSCL,LMSK, &
                       QR,DRDT,HLST,DHDT,ZH,RHOA,PRES,CEDDNSL, &
                       CEDDNIS,CENUIO,CEKAPPA,CEMOLW,CEN0,CEPSI,CEMOM2, &
                       CEMOM3,CEMOM4,CEMOM5,CEMOM6,CEMOM7,CEMOM8, &
                       CIDDNSL,CIDDNIS,CINUIO,CIKAPPA,CIMOLW,CIEPSM, &
                       CIN0,CIPSI,CIMOM2,CIMOM3,CIMOM4,CIMOM5,CIMOM6, &
                       CIMOM7,CIMOM8,DT,ILGA,LEVA,CEMOD1,CEMOD2, &
                       CEMOD3,CIMOD1,CIMOD2,CIMOD3,CONVF,IEXKAP,IINKAP)
!
      USE SCPARM, ONLY : CEDRYRB,CIDRYRB,ISEXT,ISEXTB,ISINT,ISINTB
      USE CNPARM, ONLY : INA,YNA,YPI,YSMALL
      USE SDPHYS, ONLY : ALPHC,ALPHT,CPRES,KNORM,KSATF,PPA,PPB,RGASM,RHOH2O, &
                         RL,RW1,RW2,RW3,WA,WH2O
      USE FPDEF,  ONLY : KDBL,R8
!
      IMPLICIT NONE
!
      LOGICAL, PARAMETER :: KADIAB=.FALSE.  ! SWITCH TO IMPROVE CONVERGENCE
      LOGICAL, PARAMETER :: KCALC=.TRUE.    ! SWITCH FOR DIAGNOSTIC MODE
      REAL, PARAMETER :: SVSPEC=0.0032
!      INTEGER, PARAMETER :: ITMAX=4
      INTEGER, PARAMETER :: ITMAX=7
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      LOGICAL, INTENT(IN) :: LMSK(ILGA,LEVA) !< Mask 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: PRES !< Pressure 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: HLST !< Liquid water static energy
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DHDT !< Total energy
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DRDT !< Total water mass mixing ratio tendency
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: QR !< Total water mixing ratio
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: ZH !< Height of grid cell centres
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DT !< Model time step \f$[s]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CEDDNSL !< Dry particle densities (externally mixed aerosols) for soluble aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CEDDNIS !< Density of insoluble material for externally mixed aerosol types
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CENUIO !< Number of ions in solution for externally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CEKAPPA !< Kappa parameter (aerosol hygroscopicity) for externally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOLW !< Molecular weight of ions in solution for externally mixed aerosol types
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CIDDNSL !< Dry particle densities (internally mixed aerosols) for soluble aerosol fractions
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CIDDNIS !< Dry particle densities (internally mixed aerosols) for insoluble aerosol fractions
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CINUIO !< Number of ions in solution for internally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CIKAPPA !< Kappa parameter (hygroscopicity) for externally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOLW !< Molecular weight of ions in solution for internally mixed aerosol types
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISINTB) :: CIEPSM !< Soluble fraction of mass for internally mixed aerosol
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
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEWETRB !< Radius for wet externally mixed aerosol particles
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIWETRB !< Radius for wet internally mixed aerosol particles
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: TEMP !< Temperature \f$[K]\f$ 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: SV !< Vertical profile of supersaturation
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOD1
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOD2
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CEMOD3
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOD1
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOD2
      INTEGER, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIMOD3
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RS !< saturated mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: QRV !< Water vapour mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: QRC !< Cloud water mixing ratio
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: CONVF !< Truncation error of the iterative method  
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CERC !< Critical particle radius for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CESC !< Critical particle supersaturation for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXTB) :: CETSCL !< Growth time scale parameter for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CIRC !< Critical particle radius for internally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CISC !< Critical particle supersaturation for internally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINTB) :: CITSCL !< Growth time scale parameter for internally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEXT) :: CEWMASS !< Water content for externally mixed aerosols
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISINT) :: CIWMASS !< Water content for internally mixed aerosols
!
!     INTERNAL WORK VARIABLES
!
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: CIIRD,CEIRD
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: CIWETRN,CIBK,CIDVP,CITKP, &
                                             CIRAT,CIWETRI, &
                                             CEWETRN,CEBK,CEDVP,CETKP, &
                                             CERAT,CEWETRI
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SFCTW,AK,DV,DVX,TK,TKX, &
                                           TMP1,TMP2,TMP3,ESW,SVI, &
                                           FRESL,FRESU,FRESN,FRESNT, &
                                           SVT,SVL,SVU,SVN,SVTT,QRCI, &
                                           QRCL,QRCU,QRCN,QRCT,FRAC, &
                                           TEMPI,RSN,TEMPN,QRVN,QRHYG, &
                                           HLSTHYG
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IMODN
      INTEGER :: IL, IS, L, IIT, IINKAP, IEXKAP
      REAL :: SCLF, ARAT, CORU, AMSL, ANS 
!
!-----------------------------------------------------------------------
!
      IF ( ITMAX < 1 ) CALL XIT('CNGRW',-1)
!
!     * ALLOCATE TEMPORARY ARRAYS.
!
      IF ( ISEXTB > 0 ) THEN
        ALLOCATE(CEWETRN(ILGA,LEVA,ISEXTB))
        ALLOCATE(CEWETRI(ILGA,LEVA,ISEXTB))
        ALLOCATE(CEBK   (ILGA,LEVA,ISEXTB))
        ALLOCATE(CEDVP  (ILGA,LEVA,ISEXTB))
        ALLOCATE(CETKP  (ILGA,LEVA,ISEXTB))
        ALLOCATE(CERAT  (ILGA,LEVA,ISEXTB))
        ALLOCATE(CEIRD  (ILGA,LEVA,ISEXTB))
      ENDIF
      IF ( ISINTB > 0 ) THEN
        ALLOCATE(CIWETRN(ILGA,LEVA,ISINTB))
        ALLOCATE(CIWETRI(ILGA,LEVA,ISINTB))
        ALLOCATE(CIBK   (ILGA,LEVA,ISINTB))
        ALLOCATE(CIDVP  (ILGA,LEVA,ISINTB))
        ALLOCATE(CITKP  (ILGA,LEVA,ISINTB))
        ALLOCATE(CIRAT  (ILGA,LEVA,ISINTB))
        ALLOCATE(CIIRD  (ILGA,LEVA,ISINTB))
      ENDIF
      ALLOCATE(AK     (ILGA,LEVA))
      ALLOCATE(SFCTW  (ILGA,LEVA))
      ALLOCATE(DV     (ILGA,LEVA))
      ALLOCATE(DVX    (ILGA,LEVA))
      ALLOCATE(TK     (ILGA,LEVA))
      ALLOCATE(TKX    (ILGA,LEVA))
      ALLOCATE(TMP1   (ILGA,LEVA))
      ALLOCATE(TMP2   (ILGA,LEVA))
      ALLOCATE(TMP3   (ILGA,LEVA))
      ALLOCATE(ESW    (ILGA,LEVA))
      ALLOCATE(SVI    (ILGA,LEVA))
      ALLOCATE(SVN    (ILGA,LEVA))
      ALLOCATE(RSN    (ILGA,LEVA))
      ALLOCATE(TEMPN  (ILGA,LEVA))
      ALLOCATE(QRVN   (ILGA,LEVA))
      ALLOCATE(QRHYG  (ILGA,LEVA))
      ALLOCATE(HLSTHYG(ILGA,LEVA))
      ALLOCATE(FRESN  (ILGA,LEVA))
      ALLOCATE(FRESL  (ILGA,LEVA))
      ALLOCATE(FRESU  (ILGA,LEVA))
      ALLOCATE(FRESNT (ILGA,LEVA))
      ALLOCATE(SVTT   (ILGA,LEVA))
      ALLOCATE(SVT    (ILGA,LEVA))
      ALLOCATE(SVL    (ILGA,LEVA))
      ALLOCATE(SVU    (ILGA,LEVA))
      ALLOCATE(TEMPI  (ILGA,LEVA))
      ALLOCATE(QRCI   (ILGA,LEVA))
      ALLOCATE(QRCU   (ILGA,LEVA))
      ALLOCATE(QRCL   (ILGA,LEVA))
      ALLOCATE(QRCN   (ILGA,LEVA))
      ALLOCATE(QRCT   (ILGA,LEVA))
      ALLOCATE(FRAC   (ILGA,LEVA))
      ALLOCATE(IMODN  (ILGA,LEVA))
!
!-----------------------------------------------------------------------
!     * SURFACE TENSION OF WATER.
!
      SFCTW=0.0761-1.55E-04*(TEMP-273.)
!
!     * A-TERM IN KOEHLER EQUATION (FOR CURVATURE EFFECT).
!
      AK=2.*WH2O*SFCTW/(RGASM*TEMP*RHOH2O)
!
!     * B-TERM IN KOEHLER EQUATION (FOR SOLUTE EFFECT).
!
      IF ( ISEXTB > 0 ) THEN
        CEBK=YNA
        IF ( IEXKAP /= 1 ) THEN
          CORU=1.
          DO IS=1,ISEXTB
          DO L=1,LEVA
          DO IL=1,ILGA
!
!           * NUMBER OF MOLES OF SOLUTE.
!
            AMSL=(4.*YPI/3.)*CEDDNSL(IL,L,IS)*CEDRYRB(IS)**3
            ANS=AMSL*CORU*CENUIO(IL,L,IS)/CEMOLW(IL,L,IS)
!
!           * B-TERM IN KOEHLER EQUATION (FOR SOLUTE EFFECT).
!
            CEBK(IL,L,IS)=0.75*ANS*WH2O/(YPI*RHOH2O)
          END DO
          END DO
          END DO
        ELSE
          DO IS=1,ISEXTB
          DO L=1,LEVA
          DO IL=1,ILGA
!
!           * B-TERM IN KOEHLER EQUATION (FOR SOLUTE EFFECT).
!
            CEBK(IL,L,IS)=CEKAPPA(IL,L,IS)*CEDRYRB(IS)**3
          END DO
          END DO
          END DO
        ENDIF
      ENDIF
      IF ( ISINTB > 0 ) THEN
        CIBK=YNA
        IF ( IINKAP /= 1 ) THEN
          DO IS=1,ISINTB
          DO L=1,LEVA
          DO IL=1,ILGA
            IF (     ABS(CIEPSM(IL,L,IS)-YNA) > YSMALL &
                   .AND. CIEPSM(IL,L,IS) > YSMALL                ) THEN
              ARAT=(1.-CIEPSM(IL,L,IS))/CIEPSM(IL,L,IS)
              IF ( ARAT > YSMALL ) THEN
                CORU=1./(1.+(CIDDNSL(IL,L,IS)/CIDDNIS(IL,L,IS))*ARAT)
              ELSE
                CORU=1.
              ENDIF
!
!             * NUMBER OF MOLES OF SOLUTE.
!
              AMSL=(4.*YPI/3.)*CIDDNSL(IL,L,IS)*CIDRYRB(IS)**3
              ANS=AMSL*CORU*CINUIO(IL,L,IS)/CIMOLW(IL,L,IS)
!
!             * B-TERM IN KOEHLER EQUATION (FOR SOLUTE EFFECT).
!
              CIBK(IL,L,IS)=0.75*ANS*WH2O/(YPI*RHOH2O)
            ENDIF
          END DO
          END DO
          END DO
        ELSE
          DO IS=1,ISINTB
          DO L=1,LEVA
          DO IL=1,ILGA
            IF (       ABS(CIKAPPA(IL,L,IS)-YNA) > YSMALL &
                     .AND. CIKAPPA(IL,L,IS) > YSMALL &
                 .AND. ABS(CIEPSM(IL,L,IS) -YNA) > YSMALL &
                     .AND. CIEPSM(IL,L,IS) > YSMALL              ) THEN
              ARAT=(1.-CIEPSM(IL,L,IS))/CIEPSM(IL,L,IS)
              IF ( ARAT > YSMALL ) THEN
                CORU=1./(1.+(CIDDNSL(IL,L,IS)/CIDDNIS(IL,L,IS))*ARAT)
              ELSE
                CORU=1.
              ENDIF
!
!             * B-TERM IN KOEHLER EQUATION (FOR SOLUTE EFFECT).
!
              CIBK(IL,L,IS)=CIKAPPA(IL,L,IS)*CORU*CIDRYRB(IS)**3
            ENDIF
          END DO
          END DO
          END DO
        ENDIF
      ENDIF
!
!-----------------------------------------------------------------------
!     * ASSOCIATE APPROPRIATE LOOK-UP DATA TABLES.
!
      IF ( ISEXTB > 0 ) THEN
        CALL CNRAT(CERAT,CEIRD,AK,CEBK,ILGA,LEVA,ISEXTB)
      ENDIF
      IF ( ISINTB > 0 ) THEN
        CALL CNRAT(CIRAT,CIIRD,AK,CIBK,ILGA,LEVA,ISINTB)
      ENDIF
!
!-----------------------------------------------------------------------
!     * DIFFUSIVITY OF WATER VAPOUR IN AIR (IN M**2/S).
!
      TMP1=(TEMP/273.)**1.94
      DV=(0.211E-04/(PRES*1.E-05))*TMP1
      TMP3=2.*YPI*WH2O/(RGASM*TEMP)
      TMP1=SQRT(TMP3)
      DVX=(DV/ALPHC)*TMP1
!
!     * THERMAL CONDUCTIVITY OF AIR (J/M/S/K).
!
      TK=(23.84+0.071*TEMP)*1.E-03
      TKX=(TK/(ALPHT*RHOA*CPRES))*TMP1*SQRT(WA/WH2O)
!
!     * SATURATION VAPOUR PRESSURE OVER WATER.
!
      IF ( KSATF ) THEN
        IF ( KDBL ) THEN
          TMP3=RW1+RW2/TEMP
          TMP1=EXP(TMP3)
          TMP3=RW3
          TMP2=TEMP**TMP3
        ELSE
          TMP3=RW1+RW2/TEMP
          TMP1=EXP(TMP3)
          TMP3=RW3
          TMP2=TEMP**TMP3
        ENDIF
        ESW=1.E+02*TMP1*TMP2
      ELSE
        DO L=1,LEVA
        DO IL=1,ILGA
          ESW(IL,L)=1.E+02*EXP(PPA-PPB/TEMP(IL,L))
        ENDDO
        ENDDO
      ENDIF
!
!     * MODIFIED DIFFUSIVITY, THERMAL CONDUCTIVITY, AND GROWTH TIME
!     * SCALE PARAMETER.
!
      IF ( ISEXTB > 0 ) THEN
        CALL CNTSCL(CETSCL,CEDVP,CETKP,CEWETRB,DVX,TKX,ESW,TEMP,DV,TK, &
                    ILGA,LEVA,ISEXTB)
      ENDIF
      IF ( ISINTB > 0 ) THEN
        CALL CNTSCL(CITSCL,CIDVP,CITKP,CIWETRB,DVX,TKX,ESW,TEMP,DV,TK, &
                    ILGA,LEVA,ISINTB)
      ENDIF
!
!-----------------------------------------------------------------------
!       * CALCULATE SUPERSATURATION AND PARTICLE SIZES.
!
      IF ( KCALC ) THEN
!
!       * CALCULATE INITIAL AMOUNT OF CONDENSED WATER.
!
        CALL SCWATM(QRC,CEWMASS,CIWMASS,CEN0,CEPSI,CEWETRB,CEMOM2, &
                    CEMOM3,CEMOM4,CEMOM5,CEMOM6,CEMOM7,CEMOM8, &
                    CIN0,CIPSI,CIWETRB,CIMOM2,CIMOM3,CIMOM4,CIMOM5, &
                    CIMOM6,CIMOM7,CIMOM8,ILGA,LEVA)
!
!       * SAVE INTITIAL VALUES.
!
        SVI=SV
        QRCI=QRC
        TEMPI=TEMP
        IF ( ISEXTB > 0 ) CEWETRI=CEWETRB
        IF ( ISINTB > 0 ) CIWETRI=CIWETRB
!
!       * MINIMUM POSSIBLE AMOUNT OF CONDENSED WATER AT ZERO
!       * SUPERSATURATION TO ACCOUNT FOR HYGROSCOPIC GROWTH.
!
        SVT=0.
        CALL CNIGWM(FRESN,SVN,SVT,QRCT,QRV,RS,TEMP,CERC,CESC, &
                    CEWMASS,CEWETRN,CEWETRB,CIWMASS,CIWETRN, &
                    CIWETRB,CIRC,CISC,CEBK,CETSCL,CERAT,CEIRD, &
                    CEN0,CEPSI,CEMOM2,CEMOM3,CEMOM4,CEMOM5,CEMOM6, &
                    CEMOM7,CEMOM8,CIBK,CITSCL,CIRAT,CIIRD,CIN0, &
                    CIPSI,CIMOM2,CIMOM3,CIMOM4,CIMOM5,CIMOM6, &
                    CIMOM7,CIMOM8,HLST,DHDT,QR,DRDT,ZH,PRES,AK, &
                    SVI,DT,ILGA,LEVA,CEMOD1,CEMOD2,CEMOD3,CIMOD1, &
                    CIMOD2,CIMOD3)
!
!       * ADJUST TOTAL WATER MIXING RATIO AND STATIC ENERGY TO
!       * ACCOUNT FOR MINIMUM CLOUD WATER AMOUNT. THE INITIAL
!       * TOTAL WATER MIXING RATIO ONLY ACCOUNTS FOR WATER VAPOUR
!       * LOAD, WHICH IS LOWER AND MAY BE INSUFFICIENT FOR FORMATION
!       * OF A CLOUD.
!
        QRHYG=QR+QRCT
        HLSTHYG=HLST
        IF ( .NOT.KNORM ) THEN
          HLSTHYG=HLSTHYG-RL*QRCT
        ENDIF
!
!       * IMPLIED SUPERSATURATION FOR GIVEN CLOUD WATER CONTENT.
!
!        CALL CNSBND(SVT,QRVN,RSN,TEMPN,QRC,HLSTHYG,DHDT,QRHYG,
!     1              DRDT,ZH,PRES,DT,ILGA,LEVA)
!
!       * ESTIMATED RANGE OF SUPERSATURATION (FROM SVL TO SVU).
!       * AND INITIAL GUESS FOR SUPERSATURATION (SVT).
!
!        WHERE ( SVT < -YSMALL )
!          SVL=-0.01
!          SVU=SVL*0.1
!        ELSEWHERE ( SVT > YSMALL )
!          SVU=SVT
!          SVL=SVT*0.1
!        ELSEWHERE
!          SVU=0.01
!          SVL=-0.01
!        ENDWHERE
!
!       * SELECT INITIAL SUPERSATURATION AS BEST GUESS FOR NEW VALUE
!       * AND DETERMINE RANGE OF VALUES BY SCALING BEST GUESS.
!
        SVT=MAX(SVI,1.E-04)
        SCLF=10.
!        SCLF=3.
        SVL=SVT/SCLF
        SVU=SVT*SCLF
!
!       * ENSURE PLAUSIBLE RANGE.
!
        WHERE ( .NOT. (SVT-SVL > YSMALL .AND. SVU-SVT > YSMALL) )
          FRAC=0.5
          SVT=SVL*FRAC+(1.-FRAC)*SVU
        ENDWHERE
        WHERE ( ABS(SVT) < YSMALL )
          SVT=YSMALL
        ENDWHERE
!
!       * RESIDUAL FOR INITIALLY HIGHEST SUPERSATURATION.
!
        IF ( ISEXTB > 0 ) CEWETRB=CEWETRI
        IF ( ISINTB > 0 ) CIWETRB=CIWETRI
        CALL CNIGWM(FRESU,SVN,SVU,QRCU,QRV,RS,TEMP,CERC,CESC, &
                    CEWMASS,CEWETRN,CEWETRB,CIWMASS,CIWETRN, &
                    CIWETRB,CIRC,CISC,CEBK,CETSCL,CERAT,CEIRD, &
                    CEN0,CEPSI,CEMOM2,CEMOM3,CEMOM4,CEMOM5,CEMOM6, &
                    CEMOM7,CEMOM8,CIBK,CITSCL,CIRAT,CIIRD,CIN0, &
                    CIPSI,CIMOM2,CIMOM3,CIMOM4,CIMOM5,CIMOM6, &
                    CIMOM7,CIMOM8,HLSTHYG,DHDT,QRHYG,DRDT,ZH,PRES,AK, &
                    SVI,DT,ILGA,LEVA,CEMOD1,CEMOD2,CEMOD3,CIMOD1, &
                    CIMOD2,CIMOD3)
!
!       * RESIDUAL FOR INITIALLY LOWEST SUPERSATURATION.
!
        IF ( ISEXTB > 0 ) CEWETRB=CEWETRI
        IF ( ISINTB > 0 ) CIWETRB=CIWETRI
        CALL CNIGWM(FRESL,SVN,SVL,QRCL,QRV,RS,TEMP,CERC,CESC, &
                    CEWMASS,CEWETRN,CEWETRB,CIWMASS,CIWETRN, &
                    CIWETRB,CIRC,CISC,CEBK,CETSCL,CERAT,CEIRD, &
                    CEN0,CEPSI,CEMOM2,CEMOM3,CEMOM4,CEMOM5,CEMOM6, &
                    CEMOM7,CEMOM8,CIBK,CITSCL,CIRAT,CIIRD,CIN0, &
                    CIPSI,CIMOM2,CIMOM3,CIMOM4,CIMOM5,CIMOM6, &
                    CIMOM7,CIMOM8,HLSTHYG,DHDT,QRHYG,DRDT,ZH,PRES,AK, &
                    SVI,DT,ILGA,LEVA,CEMOD1,CEMOD2,CEMOD3,CIMOD1, &
                    CIMOD2,CIMOD3)
!
!       * BI-SECTION OF RESIDUAL BASED ON THE PREVIOUS 2 RESULTS
!       * TO OBTAIN IMPROVED ESTIMATE OF SUPERSATURATION (ROOT FINDING).
!       * BASED ON WEIGHTED MEAN SO THAT THE IMPROVED ESTIMATE IS
!       * CLOSER TO THE SUPERSATURATION THAT PRODUCES THE SMALLEST
!       * RESIDUAL. ALLOW NEW ESTIMATE TO EXCEED THE INITIAL RANGE
!       * IF THE ROOT IS OUTSIDE THAT RANGE. THIS WILL BE THE CASE IF
!       * THE AMOUNT OF CONDENSED WATER FOR THE LOWER VALUE OF THE
!       * SUPERSATURATION EXCEEDS THE ADIABATIC VALUE OR IF THE
!       * RESIDUAL DOES NOT SWITCH SIGN.
!
        WHERE ( KADIAB .AND. QRCL >= QRCI .AND. SVL > YSMALL )
          SVT=(SVL/SVU)*SVL
        ELSEWHERE ( FRESU*FRESL > YSMALL )
          WHERE ( FRESL > YSMALL )
            SVT=(SVU/SVL)*SVU
          ELSEWHERE ( FRESL < -YSMALL )
            SVT=(SVL/SVU)*SVL
          ENDWHERE
        ENDWHERE
        WHERE ( ABS(SVT) < YSMALL )
          SVT=YSMALL
        ENDWHERE
!
!       * ITERATIONS TO FURTHER IMPROVE ESTIMATE OF SUPERSATURATION AND
!       * CORRESPONDING CONDENSATE DISTRIBUTION. THE MINIMIZATION OF THE
!       * RESIDUAL IS EQUIVALENT TO INCREASING THE ACCURACY OF THE
!       * WATER BUDGET.
!
        DO IIT=1,ITMAX
!
!         * RESIDUAL FROM TEMPORAL EVOLUTION OF CONDENSATE DISTRIBUTION.
!
          IF ( ISEXTB > 0 ) CEWETRB=CEWETRI
          IF ( ISINTB > 0 ) CIWETRB=CIWETRI
          CALL CNIGWM(FRESN,SVN,SVT,QRCN,QRV,RS,TEMP,CERC,CESC, &
                      CEWMASS,CEWETRN,CEWETRB,CIWMASS,CIWETRN, &
                      CIWETRB,CIRC,CISC,CEBK,CETSCL,CERAT,CEIRD, &
                      CEN0,CEPSI,CEMOM2,CEMOM3,CEMOM4,CEMOM5,CEMOM6, &
                      CEMOM7,CEMOM8,CIBK,CITSCL,CIRAT,CIIRD,CIN0, &
                      CIPSI,CIMOM2,CIMOM3,CIMOM4,CIMOM5,CIMOM6, &
                      CIMOM7,CIMOM8,HLSTHYG,DHDT,QRHYG,DRDT,ZH,PRES,AK, &
                      SVI,DT,ILGA,LEVA,CEMOD1,CEMOD2,CEMOD3,CIMOD1, &
                      CIMOD2,CIMOD3)
          IMODN=0
          DO IS=1,ISEXTB
            WHERE ( CEMOD2(:,:,IS)==2 ) IMODN(:,:)=1
          ENDDO
          DO IS=1,ISINTB
            WHERE ( CIMOD2(:,:,IS)==2 ) IMODN(:,:)=1
          ENDDO
!
!         * ESTABLISH CORRECT ORDER OF THE THREE SUPERSATURATION POINTS
!         * SO THAT SVL < SVT < SVU.
!
          WHERE ( SVT < SVL )
            SVTT=SVL
            FRESNT=FRESL
            QRCT=QRCL
            SVL=SVT
            FRESL=FRESN
            QRCL=QRCN
            SVT=SVTT
            FRESN=FRESNT
            QRCN=QRCT
          ELSEWHERE ( SVT > SVU )
            SVTT=SVU
            FRESNT=FRESU
            QRCT=QRCU
            SVU=SVT
            FRESU=FRESN
            QRCU=QRCN
            SVT=SVTT
            FRESN=FRESNT
            QRCN=QRCT
          ENDWHERE
!
!         * UPDATE LOCAL BOUNDS OF THE SUPERSATURATION INTERVAL BY
!         * REPLACING ONE OF THE BOUNDS FROM PREVIOUS CALCULATIONS
!         * WITH THE CURRENT RESULT.
!
          WHERE ( FRESN*FRESL < -YSMALL )
            SVU=SVT
            FRESU=FRESN
            QRCU=QRCN
          ELSEWHERE ( FRESN*FRESU < -YSMALL )
            SVL=SVT
            FRESL=FRESN
            QRCL=QRCN
          ELSEWHERE ( FRESL > YSMALL )
            SVL=SVT
            FRESL=FRESN
            QRCL=QRCN
          ELSEWHERE
            SVU=SVT
            FRESU=FRESN
            QRCU=QRCN
          ENDWHERE
!
!         * NEW GUESS FOR OPTIMAL SUPERSATURATION VALUE.
!
          WHERE ( KADIAB .AND. QRCL >= QRCI .AND. SVL > YSMALL )
            SVT=(SVL/SVU)*SVL
          ELSEWHERE ( FRESU*FRESL < YSMALL )
            FRAC=0.5
            SVT=SVL*FRAC+(1.-FRAC)*SVU
          ELSEWHERE ( FRESL > YSMALL )
            SVT=(SVU/SVL)*SVU
          ELSEWHERE ( FRESL < -YSMALL )
            SVT=(SVL/SVU)*SVL
          ENDWHERE
          WHERE ( ABS(SVT) < YSMALL )
            SVT=YSMALL
          ENDWHERE
        ENDDO
      ELSE
        SVT=SVSPEC
        SV=SVSPEC
      ENDIF
!
!-----------------------------------------------------------------------
!     * FINAL SUPERSATURATION AND LIQUID WATER CONTENT.
!
      IF ( KCALC ) SV=SVT
      QRC=QRCN
!
!-----------------------------------------------------------------------
!     * RESET RESULTS TO INITIAL VALUES FOR SUBSATURATED CONDITIONS.
!
      IF ( ISEXTB > 0 ) THEN
        DO IS=1,ISEXTB
          WHERE ( SVN < 0. )
            CEWETRB(:,:,IS)=CEWETRI(:,:,IS)
          ENDWHERE
        ENDDO
      ENDIF
      IF ( ISINTB > 0 ) THEN
        DO IS=1,ISINTB
          WHERE ( SVN < 0. )
            CIWETRB(:,:,IS)=CIWETRI(:,:,IS)
          ENDWHERE
        ENDDO
      ENDIF
      WHERE ( SVN < 0. )
        SV=0.
        QRC=QRCI
      ENDWHERE
!
!-----------------------------------------------------------------------
!     * DIAGNOSIS OF TRUNCATION ERROR OF THE ITERATIVE METHOD.
!
      CONVF=FRESN/MAX(SV,YSMALL)
!
!     * OVERWRITE RESULTS FLAGGED AS INVALID.
!
      WHERE ( .NOT.LMSK )
        QRC=QRCI
        TEMP=TEMPI
        RS=YNA
        SV=YNA
        QRV=YNA
        CONVF=YNA
      ENDWHERE
      IF ( ISEXT > 0 ) THEN
        DO IL=1,ILGA
        DO L=1,LEVA
          IF ( .NOT.LMSK(IL,L) ) THEN
            DO IS=1,ISEXTB
              CEWETRB(IL,L,IS)=CEWETRI(IL,L,IS)
              CEMOD1 (IL,L,IS)=INA
              CEMOD2 (IL,L,IS)=INA
              CEMOD3 (IL,L,IS)=INA
              CERC   (IL,L,IS)=YNA
              CESC   (IL,L,IS)=YNA
            ENDDO
            DO IS=1,ISEXT
              CEWMASS(IL,L,IS)=YNA
            ENDDO
          ENDIF
        ENDDO
        ENDDO
      ENDIF
      IF ( ISINT > 0 ) THEN
        DO IL=1,ILGA
        DO L=1,LEVA
          IF ( .NOT.LMSK(IL,L) ) THEN
            DO IS=1,ISINTB
              CIWETRB(IL,L,IS)=CIWETRI(IL,L,IS)
              CIMOD1 (IL,L,IS)=INA
              CIMOD2 (IL,L,IS)=INA
              CIMOD3 (IL,L,IS)=INA
              CIRC   (IL,L,IS)=YNA
              CISC   (IL,L,IS)=YNA
            ENDDO
            DO IS=1,ISINT
              CIWMASS(IL,L,IS)=YNA
            ENDDO
          ENDIF
        ENDDO
        ENDDO
      ENDIF
!
!-----------------------------------------------------------------------
!     * DEALLOCATE TEMPORARY ARRAYS.
!
      IF ( ISEXTB > 0 ) THEN
        DEALLOCATE(CEWETRN)
        DEALLOCATE(CEWETRI)
        DEALLOCATE(CEBK)
        DEALLOCATE(CEDVP)
        DEALLOCATE(CETKP)
        DEALLOCATE(CERAT)
        DEALLOCATE(CEIRD)
      ENDIF
      IF ( ISINTB > 0 ) THEN
        DEALLOCATE(CIWETRN)
        DEALLOCATE(CIWETRI)
        DEALLOCATE(CIBK)
        DEALLOCATE(CIDVP)
        DEALLOCATE(CITKP)
        DEALLOCATE(CIRAT)
        DEALLOCATE(CIIRD)
      ENDIF
      DEALLOCATE(AK)
      DEALLOCATE(SFCTW)
      DEALLOCATE(DV)
      DEALLOCATE(DVX)
      DEALLOCATE(TK)
      DEALLOCATE(TKX)
      DEALLOCATE(TMP1)
      DEALLOCATE(TMP2)
      DEALLOCATE(TMP3)
      DEALLOCATE(ESW)
      DEALLOCATE(SVI)
      DEALLOCATE(SVN)
      DEALLOCATE(RSN)
      DEALLOCATE(TEMPN)
      DEALLOCATE(QRVN)
      DEALLOCATE(QRHYG)
      DEALLOCATE(HLSTHYG)
      DEALLOCATE(FRESN)
      DEALLOCATE(FRESL)
      DEALLOCATE(FRESU)
      DEALLOCATE(FRESNT)
      DEALLOCATE(SVTT)
      DEALLOCATE(SVT)
      DEALLOCATE(SVL)
      DEALLOCATE(SVU)
      DEALLOCATE(TEMPI)
      DEALLOCATE(QRCI)
      DEALLOCATE(QRCU)
      DEALLOCATE(QRCL)
      DEALLOCATE(QRCN)
      DEALLOCATE(QRCT)
      DEALLOCATE(FRAC)
      DEALLOCATE(IMODN)
!
      END SUBROUTINE CNGRW
