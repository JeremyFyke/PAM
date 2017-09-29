      MODULE RUNINFO
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BASIC INFORMATION ABOUT EXPERIMENT AND AIR PROPERIES.
!
!     HISTORY:
!     --------
!     * SEP 19/2008 - K.VONSALZEN   ADD MUTLI LEVEL INFO
!     * AUG 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
!-----------------------------------------------------------------------
!     * GENERAL MODEL INFORMATION (NAME, LEVELS, TIME STEP).
!
      INTEGER, PARAMETER :: IMAXL=50
      TYPE MPRP
        CHARACTER(LEN=IMAXL) :: RUNNAME
        INTEGER :: PLEV, NTSTP
        REAL :: DZSFC, DT, WUP
      END TYPE MPRP
      TYPE(MPRP) :: MODL
      NAMELIST /MODNML/ MODL
!
!     * INITIAL PROPERTIES OF THE AIR.
!
      INTEGER, PARAMETER :: NPERMX=100
      TYPE AIRPRP
        REAL :: ZHI, TEMPI, PRESI, SVICLR
        REAL, DIMENSION(NPERMX) ::  SVICLD, CLDF, DTG, DTA, DRV
        INTEGER :: NPER
        INTEGER, DIMENSION(NPERMX) :: &
                  LVBOT, LVTOP, PERON, PEROFF, DTGON, DTGOFF
      END TYPE AIRPRP
      TYPE(AIRPRP) :: AIR
      NAMELIST /AIRNML/ AIR
!
      END MODULE RUNINFO
      MODULE FPDEFR
!
      INTEGER, PARAMETER :: R8 = selected_real_kind(12) ! 8 byte real
      INTEGER, PARAMETER :: R4 = selected_real_kind( 6) ! 4 byte real
      LOGICAL :: KDBL
!
      END MODULE FPDEFR
      MODULE PSIZES
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BASIC ARRAY DIMENSIONS.
!
!     HISTORY:
!     --------
!     * FEB 10/2010 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE RUNINFO
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
!-----------------------------------------------------------------------
!     * Number of grid points in horizontal direction
      INTEGER :: ITS
!     * Vertical levels in driving atmospheric model.
      INTEGER :: ILEV, ILEVP1
!
      END MODULE PSIZES
      MODULE SDPHYS
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     BASIC PHYISCAL CONSTANTS.
!
!     HISTORY:
!     --------
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
!     * BASIC PHYSICAL CONSTANTS.
!
      REAL, PARAMETER :: RHOH2O = 1.E+03         ! DENSITY OF WATER (KG/M3)
      REAL, PARAMETER :: WH2O   = 18.015E-03     ! MOLECULAR WEIGHT OF H2O (KG/MOL)
      REAL, PARAMETER :: WA     = 28.97E-03      ! MOLECULAR WEIGHT OF AIR (KG/MOL)
      REAL, PARAMETER :: RGASM  = 8.31441        ! MOLAR GAS CONSTANT (J/MOL/K)
      REAL, PARAMETER :: RGAS   = 287.04         ! GAS CONSTANT OF DRY AIR (J/KG/K)
      REAL, PARAMETER :: RGOCP  = 2./7.
      REAL, PARAMETER :: CPRES  = RGAS/RGOCP     ! HEAT CAPACITY AT CONSTANT PRESSURE
                                                 ! FOR DRY AIR (J/KG/K)
      REAL, PARAMETER :: EPS1   = 0.622          ! RATIO OF GAS CONSTANT FOR DRY
                                                 ! AIR OVER GAS CONSTANT FOR VAPOUR
      REAL, PARAMETER :: GRAV   = 9.80616        ! GRAVITATIONAL CONTSTANT (M/S2)
      REAL, PARAMETER :: RL     = 2.501E+06      ! LATENT HEAT OF VAPOURIZATION (J/KG)
!
!     * FITTING PARAMETERS FOR CALCULATION OF WATER VAPOUR SATURATION
!     * MIXING RATIO.
!
      REAL, PARAMETER :: RW1    = 53.67957
      REAL, PARAMETER :: RW2    = -6743.769
      REAL, PARAMETER :: RW3    = -4.8451
      REAL, PARAMETER :: RI1    = 23.33086
      REAL, PARAMETER :: RI2    = -6111.72784
      REAL, PARAMETER :: RI3    = 0.15215
!
      REAL, PARAMETER :: PPA    = 21.656
      REAL, PARAMETER :: PPB    = 5418.
!
      END MODULE SDPHYS
      MODULE IODAT
!
      USE FPDEFR
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      INTEGER, PARAMETER :: IMAXL=100  ! MAXIMUM LENGTH OF VARIABLE LONG NAMES
      INTEGER, PARAMETER :: ITOT=1000  ! MAXIMUM NUMBER OF FIELDS PER FILE
      INTEGER, PARAMETER :: ISMX=20    ! MAXIMUM NUMBER OF DIMENSIONS FOR IO FIELDS
!
      INTEGER, PARAMETER :: INAX=-9
      REAL(R4), PARAMETER :: YNAX=-9999., YSMALLX=1.E-20
      INTEGER, DIMENSION(ISMX) :: IDIMA
      CHARACTER(LEN=IMAXL) :: CNA, CTMP
      TYPE MODPRPV
        REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: FLD4D
        REAL, ALLOCATABLE, DIMENSION(:,:,:) :: FLD3D
        REAL, ALLOCATABLE, DIMENSION(:,:) :: FLD2D
        REAL, ALLOCATABLE, DIMENSION(:) :: FLD1D
        REAL :: FLD0D
      END TYPE MODPRPV
      TYPE(MODPRPV), DIMENSION(ITOT) :: IVARV,OVARV,RVARV
      TYPE MODPRP
        CHARACTER(LEN=IMAXL) :: NAME,LNAME,UNITS
        CHARACTER(LEN=IMAXL), DIMENSION(ISMX) :: DIM
      END TYPE MODPRP
      TYPE(MODPRP), DIMENSION(ITOT) :: IVAR,OVAR,RVAR
      NAMELIST /IVARNML/ IVAR
      NAMELIST /OVARNML/ OVAR
      NAMELIST /RVARNML/ RVAR
!
      INTEGER :: NDIM
      TYPE DIMPRP
        CHARACTER(LEN=IMAXL) :: NAME,LNAME,UNITS
        INTEGER :: SIZE,FLGI,FLGO,FLGRS,FLGX
        REAL, ALLOCATABLE, DIMENSION(:) :: VAL
      END TYPE DIMPRP
      TYPE(DIMPRP), ALLOCATABLE, DIMENSION(:) :: DIM,DIMT
!
      END MODULE IODAT
      MODULE IODATIF
!
      INTERFACE
        SUBROUTINE W1DFLD(CNAME,AVAR,IDIM1,J1,J2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1
        INTEGER, OPTIONAL :: J1,J2
        END SUBROUTINE W1DFLD
!
        SUBROUTINE W2DFLD(CNAME,AVAR,IDIM1,IDIM2,J1,J2,K1,K2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1,IDIM2
        INTEGER, OPTIONAL :: J1,J2,K1,K2
        END SUBROUTINE W2DFLD
!
        SUBROUTINE W3DFLD(CNAME,AVAR,IDIM1,IDIM2,IDIM3, &
                          J1,J2,K1,K2,L1,L2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3
        INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2
        END SUBROUTINE W3DFLD
!
        SUBROUTINE W4DFLD(CNAME,AVAR,IDIM1,IDIM2,IDIM3,IDIM4, &
                          J1,J2,K1,K2,L1,L2,M1,M2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3,IDIM4) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3,IDIM4
        INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2,M1,M2
        END SUBROUTINE W4DFLD
!
        SUBROUTINE W1DFLDRS(CNAME,AVAR,IDIM1,J1,J2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1
        INTEGER, OPTIONAL :: J1,J2
        END SUBROUTINE W1DFLDRS
!
        SUBROUTINE W2DFLDRS(CNAME,AVAR,IDIM1,IDIM2,J1,J2,K1,K2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1,IDIM2
        INTEGER, OPTIONAL :: J1,J2,K1,K2
        END SUBROUTINE W2DFLDRS
!
        SUBROUTINE W3DFLDRS(CNAME,AVAR,IDIM1,IDIM2,IDIM3, &
                            J1,J2,K1,K2,L1,L2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3
        INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2
        END SUBROUTINE W3DFLDRS
!
        SUBROUTINE W4DFLDRS(CNAME,AVAR,IDIM1,IDIM2,IDIM3,IDIM4, &
                            J1,J2,K1,K2,L1,L2,M1,M2)
        CHARACTER(LEN=*), INTENT(IN) :: CNAME
        REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3,IDIM4) :: AVAR
        INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3,IDIM4
        INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2,M1,M2
        END SUBROUTINE W4DFLDRS
      END INTERFACE
!
      END MODULE IODATIF
      PROGRAM PAM_PRE
!
      USE FPDEFR          ! FLOATING POINT PRECISION INFORMATION
      USE RUNINFO         ! ATMOSPHERIC PROPERTIES AND OTHER INFORMATION
                          ! ABOUT GENERAL SETUP OF SIMULATION.
      USE PSIZES          ! CONTAINS DIMENSIONAL PARAMETERS FOR
                          ! ATMOSPHERIC MODEL
      USE IODAT           ! CONTAINS VARIABLES THAT ARE WRITTEN TO THE
                          ! OUTPUT FILE
      USE IODATIF         ! CONTAINS I/O SUBROUTINE INTERFACE DEFITIONS
      USE SDPHYS          ! PHYSICAL CONSTANTS
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=50) :: CFILE,CFILX
!
      REAL, ALLOCATABLE, DIMENSION(:,:) :: QR, QRV, QRC, RI, &
                                           RELHI, RELHIB, QRB, QRVB, &
                                           WG, TMP1, TMP2, TMP3, &
                                           ESW, RS, PHI, PFI, THI, &
                                           TFI, DP, VITRM, SVI, USPD, &
                                           ZCLF, ZCDNROW, USPDF, &
                                           PERTA, PERRV, TFIX, PFIX, &
                                           RHOA, TFIXX, THIXX
      REAL, ALLOCATABLE, DIMENSION(:) :: SMFRAC, THLIQG, ZO, &
                                         MODTIM, GTROW, ZHI, ZFI, &
                                         ZFIX, USTAR, PBLI, DZ, RHIP
!
      REAL, PARAMETER :: YSPDAY=24.*60.*60.
!
!     * INPUT/OUTPUT FILE UNIT NUMBERS.
!
      DATA NUPAR /5 /
!
!-----------------------------------------------------------------------
!     * OPEN AND READ FILE THAT CONTAINS BASIC INFORMATION ABOUT THE
!     * AIR PROPERTIES.
!
      OPEN(NUPAR,FILE='SCMPRE')
!
!-----------------------------------------------------------------------
!     * READ IN BASIC INFORMATION ABOUT SIMULATION (E.G. NAME, VERTICAL
!     * LEVELS, TIME STEP ETC.).
!
      MODL%NTSTP=INAX
      READ(NUPAR,NML=MODNML)
!
!-----------------------------------------------------------------------
!     * GRID DIMENSIONS.
!
      ILEV=MODL%PLEV   ! NUMBER OF VERTICAL GRID CELLS FOR ATMOSPHERE
      ILEVP1=ILEV+1
      ITS=MODL%NTSTP   ! NUMBER OF TIME STEPS
!
!-----------------------------------------------------------------------
!     * READ FILE THAT CONTAINS INFORMATION ABOUT AIR PROPERTIES.
!
      AIR%NPER=0
      AIR%CLDF=0.
      AIR%DTG=0.
      AIR%DTA=0.
      AIR%DRV=0.
      AIR%DTGON=1
      AIR%DTGOFF=1
      AIR%PERON=1
      AIR%PEROFF=1
      AIR%ZHI=0.
      REWIND(NUPAR)
      READ(NUPAR,NML=AIRNML)
      REWIND(NUPAR)
!
!-----------------------------------------------------------------------
!     * CHECK INPUT INFORMATION AND TRIM.
!
      CALL CHKIO
      CFILE=TRIM(MODL%RUNNAME)
      IF ( MODL%NTSTP == INAX ) CALL XIT('MAIN',-1)
      DT=MODL%DT
!
!-----------------------------------------------------------------------
!     * ALLOCATE MEMORY.
!
      ALLOCATE(MODTIM (ITS))
      ALLOCATE(DZ     (ILEV))
      ALLOCATE(ZHI    (ILEV))
      ALLOCATE(ZFI    (0:ILEV))
      ALLOCATE(QR     (ILEV,ITS))
      ALLOCATE(QRV    (ILEV,ITS))
      ALLOCATE(QRC    (ILEV,ITS))
      ALLOCATE(ZCDNROW(ILEV,ITS))
      ALLOCATE(RELHI  (ILEV,ITS))
      ALLOCATE(RELHIB (ILEV,ITS))
      ALLOCATE(QRB    (ILEV,ITS))
      ALLOCATE(QRVB   (ILEV,ITS))
      ALLOCATE(WG     (ILEV,ITS))
      ALLOCATE(TMP1   (ILEV,ITS))
      ALLOCATE(TMP2   (ILEV,ITS))
      ALLOCATE(TMP3   (ILEV,ITS))
      ALLOCATE(ESW    (ILEV,ITS))
      ALLOCATE(RS     (ILEV,ITS))
      ALLOCATE(RHOA   (ILEV,ITS))
      ALLOCATE(PHI    (ILEV,ITS))
      ALLOCATE(PFI    (0:ILEV,ITS))
      ALLOCATE(PFIX   (1:ILEVP1,ITS))
      ALLOCATE(DP     (ILEV,ITS))
      ALLOCATE(VITRM  (ILEV,ITS))
      ALLOCATE(THI    (ILEV,ITS))
      ALLOCATE(RHIP   (ILEV))
      ALLOCATE(TFI    (0:ILEV,ITS))
      ALLOCATE(TFIXX  (0:ILEV,ITS))
      ALLOCATE(TFIX   (1:ILEVP1,ITS))
      ALLOCATE(ZFIX   (1:ILEVP1))
      ALLOCATE(SVI    (ILEV,ITS))
      ALLOCATE(ZCLF   (ILEV,ITS))
      ALLOCATE(USPD   (ILEV,ITS))
      ALLOCATE(USPDF  (ILEV,ITS))
      ALLOCATE(RI     (ILEV,ITS))
      ALLOCATE(PERTA  (ILEV,ITS))
      ALLOCATE(PERRV  (ILEV,ITS))
!
      ALLOCATE(USTAR  (ITS))
      ALLOCATE(ZO     (ITS))
      ALLOCATE(THLIQG (ITS))
      ALLOCATE(GTROW  (ITS))
      ALLOCATE(PBLI   (ITS))
!
      ALLOCATE(THIXX(ILEV,ITS))
!
!-----------------------------------------------------------------------
!     * MODEL TIME.
!
      DO IZ=1,ITS
        MODTIM(IZ)=REAL(IZ-1)*DT
      ENDDO
!
!     * VERTICAL LEVEL HEIGHTS (IN METRES). "F" REFERS TO GRID CELL
!     * INTERFACES, "H" TO MID-POINTS.
!
      DZ=MODL%DZSFC
      ZFI(ILEV)=AIR%ZHI
      ZFI(ILEV-1)=ZFI(ILEV)+1.5*DZ(ILEV)
      DO IZ=ILEV-2,0,-1
        ZFI(IZ)=ZFI(IZ+1)+DZ(IZ+1)
      ENDDO
      ZHI(ILEV)=DZ(ILEV)
      DO IZ=ILEV-1,1,-1
        ZHI(IZ)=ZHI(IZ+1)+DZ(IZ+1)
      ENDDO
!
!-----------------------------------------------------------------------
!     * READ PROFILES OF TEMPERATURE, RELATIVE HUMIDITY, AND HORIZONTAL
!     * WIND SPEED. IT IS ASSUMED THAT CONTINUOUS VERTICAL PROFILES ARE
!     * AVAILABLE ABOVE A MIMINUM AND BELOW A MAXIMUM ALTITUDE, ACCORDING
!     * TO AIRCRAFT ALTITUDE RANGE.
!
      OPEN(33,FILE='PROFDAT')
      READ(33,'(1X)')
      IZT=0
      DO IZ=1,2*ILEV
        READ(33,'(F8.0)',END=777) ZTMP
        IF ( ZTMP > MODL%PLEV*MODL%DZSFC+1.E-20 ) GOTO 777
        IZT=IZT+1
        IF ( IZ == 1 ) THEN
          ZHIN=ZTMP
        ELSE
          IF ( ABS((ZTMP-ZTMPP)-MODL%DZSFC) > 1.E-20 ) &
            CALL XIT('MAIN',-2)
        ENDIF
        ZTMPP=ZTMP
      ENDDO
 777  CONTINUE
      ILEVI=IZT
      REWIND(33)
      READ(33,'(1X)')
!
!     * CHECK IF POINT IS EITHER A GRID POINT VALUE
!
      IF ( .NOT. MOD(ZHIN,MODL%DZSFC) < 1.E-20 ) CALL XIT('MAIN',-3)
      IF ( MOD(ZHIN,MODL%DZSFC) < 1.E-20 ) THEN
        IZT=NINT(ZHIN/MODL%DZSFC)-1
      ENDIF
      INUM=ILEVI
      IF ( INUM < 1 ) CALL XIT('MAIN',-4)
      IF ( INUM+IZT < MODL%PLEV ) THEN
        PRINT*,'REQUESTED NUMBER OF LEVELS = ',MODL%PLEV
        PRINT*,'AVAILABLE NUMBER OF LEVELS = ',INUM+IZT
        CALL XIT('MAIN',-5)
      ENDIF
!
!     * READ FIRST INTERFACE VALUE, IF AVAILABLE
!
      IZT=ILEV-IZT
      DO ILX=1,INUM
!
!       * READ GRID POINT VALUE
!
        READ(33,'(F8.0,3X,F7.3,9X,E10.5,9X,E10.5,9X,E10.5,9X,E10.5)') &
                ZHIP,THIP,RHIPT,UIP,ACLIP,ACDNC
        THI(IZT,:)=THIP
        USPD(IZT,:)=UIP
        RHIP(IZT)=MIN(RHIPT/100.,1.)
        QRC(IZT,:)=MAX(0.,ACLIP)*1.E-03
        ZCDNROW(IZT,:)=MAX(0.,ACDNC)*1.E+06
!
!       * LINEAR INTERPOLATION BETWEEN LOWEST AVAILABLE LEVEL AND GROUND
!
        IF ( ILX==1 ) THEN
          DO IZ=IZT+1,ILEV
            THI(IZ,:)=AIR%TEMPI+(THI(IZT,:)-AIR%TEMPI) &
                             *(ZHI(IZ)-AIR%ZHI)/(ZHI(IZT)-AIR%ZHI)
            USPD(IZ,:)=USPD(IZT,:) &
                             *(ZHI(IZ)-AIR%ZHI)/(ZHI(IZT)-AIR%ZHI)
            RHIP(IZ)=RHIP(IZT)
            QRC(IZ,:)=QRC(IZT,:)
            ZCDNROW(IZ,:)=ZCDNROW(IZT,:)
          ENDDO
        ENDIF
        IZT=IZT-1
      ENDDO
!
!     * SMOOTH WIND SPEED PROFILE, IF APPLICABLE.
!
      IOFF=0
      DO IZ=1,ILEV
        IZTT=0
        USPDF(IZ,:)=0.
        DO IZT=IZ-IOFF,IZ+IOFF
          IF ( IZT <= ILEV .AND. IZT >= 1) THEN
            USPDF(IZ,:)=USPDF(IZ,:)+USPD(IZT,:)
            IZTT=IZTT+1
          ENDIF
        ENDDO
        USPDF(IZ,:)=USPDF(IZ,:)/REAL(IZTT)
      ENDDO
      USPD=USPDF
!
!     * TEMPERATURE (IN KELVIN).
!
      TFI(ILEV,:)=AIR%TEMPI
      DO IZ=ILEV-1,1,-1
        WGT=(ZFI(IZ)-ZHI(IZ+1))/(ZHI(IZ)-ZHI(IZ+1))
        TFI(IZ,:)=WGT*THI(IZ,:)+(1.-WGT)*THI(IZ+1,:)
      ENDDO
      TFI(0,:)=THI(1,:)
!
!     * VERTICAL PRESSURE LEVELS, BASED ON HYDROSTATIC ASSUMPTION AND
!     * IDEAL GAS LAW (IN PASCAL).
!
      PFI(ILEV,:)=AIR%PRESI
      DO IZ=ILEV-1,0,-1
        PFI(IZ,:)=PFI(IZ+1,:)*EXP(-GRAV*DZ(IZ+1)/(RGAS*THI(IZ+1,:)))
      ENDDO
      PHI(ILEV,:)=PFI(ILEV,:)*EXP(-GRAV*(ZHI(ILEV)-ZFI(ILEV)) &
                                 /(RGAS*TFI(ILEV,:)))
      DO IZ=ILEV-1,1,-1
        PHI(IZ,:)=PHI(IZ+1,:)*EXP(-GRAV*(ZHI(IZ)-ZHI(IZ+1)) &
                                 /(RGAS*TFI(IZ,:)))
      ENDDO
      RHOA=PHI/(RGAS*THI)
!
!     * PRESSURE LEVEL DEPTH AND SCALING FACTOR FOR CALCULATION
!     * OF VERTICAL INTEGRALS.
!
      DO IZ=1,ILEV
        DP(IZ,:)=PFI(IZ,:)-PFI(IZ-1,:)
      ENDDO
      VITRM=DP/GRAV
!
!     * SATURATION MIXING RATIO (IN KG/KG).
!
      LENG=ILEV*ITS
      TMP3=RW1+RW2/THI
      KDBL=.TRUE.
      IF ( KDBL ) THEN
        CALL VEXP(TMP1,TMP3,LENG)
      ELSE
        CALL VSEXP(TMP1,TMP3,LENG)
      ENDIF
      TMP3=RW3
      IF ( KDBL) THEN
        CALL VPOW(TMP2,THI,TMP3,LENG)
      ELSE
        CALL VSPOW(TMP2,THI,TMP3,LENG)
      ENDIF
      ESW=1.E+02*TMP1*TMP2
      RS=EPS1*ESW/( PHI-ESW )
!
!     * INITIAL SUPERSATURATION IN CLOUDY PART OF THE GRID CELLS.
!     * USED TO GENERATE TOTAL WATER MIXING RATIO IN THE FOLLOWING.
!
      SVI=0.
!
!     * CORRESPONDING RELATIVE HUMIDITY FOR CLOUDY CONDITIONS.
!
      DO IZ=ILEV,1,-1
        RELHI(IZ,:)=SVI(IZ,:)+RHIP(IZ)
      ENDDO
!
!     * TOTAL WATER MIXING, CLOUD WATER AND WATER VAPOUR
!     * MIXING RATIO IN THE CLOUDY PARTS OF THE GRID CELLS.
!
      QRV=RS*RELHI/(1.+RS*(1.-RELHI)/EPS1)
      QRC=QRC/RHOA
      QR=QRV+QRC
!
!     * FRACTION OF GRID CELL IN WHICH LIQUID CLOUD WATER OCCURS.
!
      ZCLF=0.
!
!     * ADD SPECIFIED TEMPERATURE AND MOISTURE PERTURBATIONS.
!
      PERTA=0.
      PERRV=0.
      DO NC=1,AIR%NPER
        IF ( ABS(AIR%DTA(NC)) > 1.E-09 ) &
          PERTA(AIR%LVTOP(NC):AIR%LVBOT(NC), &
                 AIR%PERON(NC):AIR%PEROFF(NC))=AIR%DTA(NC)/YSPDAY
        IF ( ABS(AIR%DRV(NC)) > 1.E-09 ) &
          PERRV(AIR%LVTOP(NC):AIR%LVBOT(NC), &
                 AIR%PERON(NC):AIR%PEROFF(NC))=AIR%DRV(NC)/YSPDAY
      ENDDO
!
!     * LONGWAVE COOLING OF THE ATMOSPHERE (K/SEC)
!
      PERTA=PERTA-0.1/YSPDAY
!
!     * RESOLVED (WG) VERTICAL VELOCITY (M/SEC).
!
      DO IZ=1,ILEV
        WG(IZ,:)=-0.E-09*ZHI(IZ)
      ENDDO
!
!     * FRICTION VELOCITY (M/SEC, USED TO INITIALIZE CALCULATIONS).
!
      USTAR=0.2
!
!     * RICHARDSON NUMBER (DIMENSIONLESS, USED TO INITIALIZE CALCULATIONS).
!
      RI=0.
!
!     * BOUNDARY LAYER TOP LEVEL INDEX (DIMENSIONLESS, USED TO INITIALIAZE CALCULATIONS).
!
      PBLI=ILEV
!
!     * AERODYNAMIC SURFACE ROUGHNESS (M, ONLY USED FOR LAND SURFACES).
!
      ZO=0.0001
!
!     * SELECT MAXIMUM CLOUD DROPLET NUMBER CONCENTRATION.
!
      DO IT=1,ITS
        ACDNC=0.
        DO IZ=1,ILEV
          IF ( ZCDNROW(IZ,IT) > ACDNC ) ACDNC=ZCDNROW(IZ,IT)
        ENDDO
        ZCDNROW(:,IT)=ACDNC
      ENDDO
!
!-----------------------------------------------------------------------
!     * LAND-SURFACE PROPERTIES.
!
      GTROW=AIR%TEMPI    ! SURFACE TEMPERATURE (K, FROM CLASS).
      DO NC=1,AIR%NPER
        GTROW(AIR%DTGON(NC):AIR%DTGOFF(NC))= &
                      GTROW(AIR%DTGON(NC):AIR%DTGOFF(NC))+AIR%DTG(NC)
      ENDDO
!
!     * SOIL WATER CONTENT (KG/KG).
!
      THLIQG=1.
!
!=======================================================================
!     * OUTPUT.
!=======================================================================
!     * DEFINITION OF FIELD DIMENSIONS.
!
      ZFIX(1:ILEVP1)=ZFI(0:ILEV)
      CALL SETNCDIM(ZHI,ZFIX,MODTIM,ILEV,ILEVP1,ITS)
!
!     * INITIALIZE INPUT AND OUTPUT ARRAYS.
!
      CALL INITIO
!
!     * WRITE ATMOSPHERIC BOUNDARY CONDITIONS FOR CLOUD AND PLA
!     * PARAMETERIZATIONS.
!
      CALL W0DFLD('delt',DT)
!
      PFIX(1:ILEVP1,:)=PFI(0:ILEV,:)
      CALL W2DFLD('paf',PFIX,ILEVP1,ITS)
      CALL W2DFLD('pa',PHI,ILEV,ITS)
      TFIX(1:ILEVP1,:)=TFI(0:ILEV,:)
      CALL W2DFLD('taf',TFIX,ILEVP1,ITS)
      CALL W2DFLD('ta',THI,ILEV,ITS)
      CALL W2DFLD('ua',USPD,ILEV,ITS)
      CALL W2DFLD('wa',WG,ILEV,ITS)
      CALL W2DFLD('rv',QRV,ILEV,ITS)
      CALL W2DFLD('rl',QRC,ILEV,ITS)
      CALL W2DFLD('perta',PERTA,ILEV,ITS)
      CALL W2DFLD('perrv',PERRV,ILEV,ITS)
      CALL W1DFLD('rliqgnd',THLIQG,ITS)
      CALL W1DFLD('zo',ZO,ITS)
      CALL W1DFLD('tsurf',GTROW,ITS)
!
!     * WRITE BOUNDARY CONDITIONS TO OUTPUT FILE.
!
      CFILX=TRIM(CFILE)//'_bnd'
      CALL WNCDAT(CFILX)
!
!-----------------------------------------------------------------------
!     * WRITE INITIAL PROGNOSTIC FIELDS TO RESTART FILE.
!
      CALL W0DFLDRS('tstep',REAL(0))
      CALL W0DFLDRS('ustar',USTAR(1))
      CALL W1DFLDRS('ua',USPD(:,1),ILEV)
      CALL W1DFLDRS('ta',THI(:,1),ILEV)
      CALL W1DFLDRS('rv',QRV(:,1),ILEV)
      CALL W1DFLDRS('rl',QRC(:,1),ILEV)
      CALL W1DFLDRS('clf',ZCLF(:,1),ILEV)
      CALL W1DFLDRS('cldnc',ZCDNROW(:,1),ILEV)
      CALL W1DFLDRS('ri',RI(:,1),ILEV)
      CALL W0DFLDRS('indpbl',PBLI(1))
!
!     * WRITE THE DATA.
!
      CFILX=TRIM(CFILE)//'_tini'
      CALL WNCDATRS(CFILX)
!
      END PROGRAM PAM_PRE
      SUBROUTINE SETNCDIM(ALEV,ALEV1,ATIME,ILEV,ILEV1,ITIME)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      INTEGER, INTENT(IN) :: ILEV,ILEV1,ITIME
      REAL, INTENT(IN), DIMENSION(ILEV)    :: ALEV
      REAL, INTENT(IN), DIMENSION(ILEV1)   :: ALEV1
      REAL, INTENT(IN), DIMENSION(ITIME)   :: ATIME
!
!     * DEFINE NETCDF DIMENSIONS AND ASSOCIATE WITH DIMENSIONS
!     * IN THE MODEL.
!
      NDIM=10
      ALLOCATE(DIM(NDIM))
      DIM(:)%FLGI=0
      DIM(:)%FLGO=0
      DIM(:)%FLGRS=0
      DO ND=1,NDIM
      DO I=1,IMAXL
        DIM(ND)%NAME(I:I)=' '
        DIM(ND)%UNITS(I:I)=' '
        DIM(ND)%LNAME(I:I)=' '
      ENDDO
      ENDDO
!
      DIM(1)%NAME (1:12)='level       '
      DIM(1)%LNAME(1:12)='Altitude    '
      DIM(1)%UNITS(1:12)='m           '
      DIM(1)%SIZE=ILEV
      ALLOCATE(DIM(1)%VAL(DIM(1)%SIZE))
      DIM(1)%VAL(:)=ALEV(:)
!
      DIM(2)%NAME (1:12)='level1      '
      DIM(2)%LNAME(1:35)='Altitude of grid cell interfaces   '
      DIM(2)%UNITS(1:12)='m           '
      DIM(2)%SIZE=ILEV+1
      ALLOCATE(DIM(2)%VAL(DIM(2)%SIZE))
      DIM(2)%VAL(:)=ALEV1(:)
!
      DIM(3)%NAME (1:12)='time        '
      DIM(3)%LNAME(1:12)='Model time  '
      DIM(3)%UNITS(1:12)='s           '
      DIM(3)%SIZE=ITIME
      ALLOCATE(DIM(3)%VAL(DIM(3)%SIZE))
      DIM(3)%VAL(:)=ATIME(:)
!
      END SUBROUTINE SETNCDIM
      SUBROUTINE INITIO
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
!     * INITIALIZATIONS.
!
      DO IT=1,IMAXL
        CNA(IT:IT) = '*'
      ENDDO
      DO IT=1,ITOT
        IVAR(IT)%NAME=CNA
        IVAR(IT)%LNAME=CNA
        IVAR(IT)%UNITS=CNA
        IVAR(IT)%DIM=CNA
        IVARV(IT)%FLD0D=-YNAX
      ENDDO
      DO IT=1,ITOT
        OVAR(IT)%NAME=CNA
        OVAR(IT)%LNAME=CNA
        OVAR(IT)%UNITS=CNA
        OVAR(IT)%DIM=CNA
        OVARV(IT)%FLD0D=-YNAX
      ENDDO
      DO IT=1,ITOT
        RVAR(IT)%NAME=CNA
        RVAR(IT)%LNAME=CNA
        RVAR(IT)%UNITS=CNA
        RVAR(IT)%DIM=CNA
        RVARV(IT)%FLD0D=-YNAX
      ENDDO
!
!     * OPEN AND READ NAMELISTS.
!
      OPEN(20,FILE='OUTPUT')
      OPEN(30,FILE='RESTART')
      READ(20,NML=OVARNML)
      READ(30,NML=RVARNML)
!
!     * SAVE DIMENSIONS AND ALLOCATE MEMORY FOR I/O ARRAYS.
!
      DO IT=1,ITOT
        IF ( IVAR(IT)%NAME /= CNA ) THEN
          IF ( .NOT.(IVAR(IT)%LNAME /= CNA &
               .AND. IVAR(IT)%UNITS /= CNA) ) THEN
            PRINT*,'MISSING LNAME OR UNITS FOR INPUT VARIABLE ', &
                    TRIM(IVAR(IT)%NAME)
            CALL XIT('INITIO',-1)
          ENDIF
          DO ITX=1,IT-1
            IF ( TRIM(IVAR(IT)%NAME) == TRIM(IVAR(ITX)%NAME) ) THEN
              PRINT*,'MULTIPLE OCCURRENCES OF INPUT VARIABLE ', &
                      TRIM(IVAR(IT)%NAME)
              CALL XIT('INITIO',-2)
            ENDIF
          ENDDO
          IDIM=0
          DO IS=1,ISMX
            CTMP=IVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              ICHK=0
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIM(ND)%FLGI=1
                  IDIMA(IDIM)=DIM(ND)%SIZE
                  IF ( DIM(ND)%SIZE == INAX ) THEN
                    PRINT*,'DIMENSION ',TRIM(DIM(ND)%NAME),' UNDEFINED'
                    CALL XIT ('INITIO',-3)
                  ENDIF
                  ICHK=1
                ENDIF
              ENDDO
              IF ( ICHK == 0 ) THEN
                PRINT*,'INCORRECT DIMENSION FOR INPUT VARIABLE ', &
                       TRIM(IVAR(IT)%NAME)
                CALL XIT('INITIO',-4)
              ENDIF
            ENDIF
          ENDDO
          IF ( IDIM == 0 ) THEN
            IVARV(IT)%FLD0D=YNAX
          ELSE IF ( IDIM == 1 ) THEN
            ALLOCATE(IVARV(IT)%FLD1D(IDIMA(1)))
            IVARV(IT)%FLD1D(:)=YNAX
          ELSE IF ( IDIM == 2 ) THEN
            ALLOCATE(IVARV(IT)%FLD2D(IDIMA(1),IDIMA(2)))
            IVARV(IT)%FLD2D(:,:)=YNAX
          ELSE IF ( IDIM == 3 ) THEN
            ALLOCATE(IVARV(IT)%FLD3D(IDIMA(1),IDIMA(2),IDIMA(3)))
            IVARV(IT)%FLD3D(:,:,:)=YNAX
          ELSE IF ( IDIM == 4 ) THEN
            ALLOCATE(IVARV(IT)%FLD4D(IDIMA(1),IDIMA(2),IDIMA(3), &
                                                            IDIMA(4)))
            IVARV(IT)%FLD4D(:,:,:,:)=YNAX
          ELSE
            CALL XIT('INITIO',-5)
          ENDIF
        ENDIF
      ENDDO
      DO IT=1,ITOT
        IF ( OVAR(IT)%NAME /= CNA ) THEN
          IF ( .NOT.(OVAR(IT)%LNAME /= CNA &
               .AND. OVAR(IT)%UNITS /= CNA) ) THEN
            PRINT*,'MISSING LNAME OR UNITS FOR OUTPUT VARIABLE ', &
                    TRIM(OVAR(IT)%NAME)
            CALL XIT('INITIO',-6)
          ENDIF
          DO ITX=1,IT-1
            IF ( TRIM(OVAR(IT)%NAME) == TRIM(OVAR(ITX)%NAME) ) THEN
              PRINT*,'MULTIPLE OCCURRENCES OF OUTPUT VARIABLE ', &
                      TRIM(OVAR(IT)%NAME)
              CALL XIT('INITIO',-7)
            ENDIF
          ENDDO
          IDIM=0
          DO IS=1,ISMX
            CTMP=OVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              ICHK=0
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIM(ND)%FLGO=1
                  IDIMA(IDIM)=DIM(ND)%SIZE
                  IF ( DIM(ND)%SIZE == INAX ) THEN
                    PRINT*,'DIMENSION ',TRIM(DIM(ND)%NAME),' UNDEFINED'
                    CALL XIT ('INITIO',-8)
                  ENDIF
                  ICHK=1
                ENDIF
              ENDDO
              IF ( ICHK == 0 ) THEN
                PRINT*,'INCORRECT DIMENSION FOR OUTPUT VARIABLE ', &
                       TRIM(OVAR(IT)%NAME)
                CALL XIT('INITIO',-9)
              ENDIF
            ENDIF
          ENDDO
          IF ( IDIM == 0 ) THEN
            OVARV(IT)%FLD0D=YNAX
          ELSE IF ( IDIM == 1 ) THEN
            ALLOCATE(OVARV(IT)%FLD1D(IDIMA(1)))
            OVARV(IT)%FLD1D(:)=YNAX
          ELSE IF ( IDIM == 2 ) THEN
            ALLOCATE(OVARV(IT)%FLD2D(IDIMA(1),IDIMA(2)))
            OVARV(IT)%FLD2D(:,:)=YNAX
          ELSE IF ( IDIM == 3 ) THEN
            ALLOCATE(OVARV(IT)%FLD3D(IDIMA(1),IDIMA(2),IDIMA(3)))
            OVARV(IT)%FLD3D(:,:,:)=YNAX
          ELSE IF ( IDIM == 4 ) THEN
            ALLOCATE(OVARV(IT)%FLD4D(IDIMA(1),IDIMA(2),IDIMA(3), &
                                                            IDIMA(4)))
            OVARV(IT)%FLD4D(:,:,:,:)=YNAX
          ELSE
            CALL XIT('INITIO',-10)
          ENDIF
        ENDIF
      ENDDO
      DO IT=1,ITOT
        IF ( RVAR(IT)%NAME /= CNA ) THEN
          IF ( .NOT.(RVAR(IT)%LNAME /= CNA &
               .AND. RVAR(IT)%UNITS /= CNA) ) THEN
            PRINT*,'MISSING LNAME OR UNITS FOR RESTART VARIABLE ', &
                    TRIM(RVAR(IT)%NAME)
            CALL XIT('INITIO',-11)
          ENDIF
          DO ITX=1,IT-1
            IF ( TRIM(RVAR(IT)%NAME) == TRIM(RVAR(ITX)%NAME) ) THEN
              PRINT*,'MULTIPLE OCCURRENCES OF RESTART VARIABLE ', &
                      TRIM(RVAR(IT)%NAME)
              CALL XIT('INITIO',-12)
            ENDIF
          ENDDO
          IDIM=0
          DO IS=1,ISMX
            CTMP=RVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              ICHK=0
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIM(ND)%FLGRS=1
                  IDIMA(IDIM)=DIM(ND)%SIZE
                  IF ( DIM(ND)%SIZE == INAX ) THEN
                    PRINT*,'DIMENSION ',TRIM(DIM(ND)%NAME),' UNDEFINED'
                    CALL XIT ('INITIO',-13)
                  ENDIF
                  ICHK=1
                ENDIF
              ENDDO
              IF ( ICHK == 0 ) THEN
                PRINT*,'INCORRECT DIMENSION FOR RESTART VARIABLE ', &
                       TRIM(RVAR(IT)%NAME)
                CALL XIT('INITIO',-14)
              ENDIF
            ENDIF
          ENDDO
          IF ( IDIM == 0 ) THEN
            RVARV(IT)%FLD0D=YNAX
          ELSE IF ( IDIM == 1 ) THEN
            ALLOCATE(RVARV(IT)%FLD1D(IDIMA(1)))
            RVARV(IT)%FLD1D(:)=YNAX
          ELSE IF ( IDIM == 2 ) THEN
            ALLOCATE(RVARV(IT)%FLD2D(IDIMA(1),IDIMA(2)))
            RVARV(IT)%FLD2D(:,:)=YNAX
          ELSE IF ( IDIM == 3 ) THEN
            ALLOCATE(RVARV(IT)%FLD3D(IDIMA(1),IDIMA(2),IDIMA(3)))
            RVARV(IT)%FLD3D(:,:,:)=YNAX
          ELSE IF ( IDIM == 4 ) THEN
            ALLOCATE(RVARV(IT)%FLD4D(IDIMA(1),IDIMA(2),IDIMA(3), &
                                                             IDIMA(4)))
            RVARV(IT)%FLD4D(:,:,:,:)=YNAX
          ELSE
            CALL XIT('INITIO',-15)
          ENDIF
        ENDIF
      ENDDO
!
!     * CLOSE INPUT FILES.
!
      CLOSE(11)
      CLOSE(12)
!
      END SUBROUTINE INITIO
      SUBROUTINE W0DFLD(CNAME,AVAR)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL :: AVAR
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ABS(OVARV(IT)%FLD0D+YNAX) > YSMALLX &
              .AND. TRIM(OVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
          OVARV(IT)%FLD0D=AVAR
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME),' IN LIST OF IO VARIABLES'
        CALL XIT('W0DFLD',-1)
      ENDIF
!
      END SUBROUTINE W0DFLD
      SUBROUTINE W1DFLD(CNAME,AVAR,IDIM1,J1,J2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1
      INTEGER, OPTIONAL :: J1,J2
      INTEGER :: J1T,J2T
      INTEGER, DIMENSION(1) :: ISHAPE
!
      IF ( PRESENT(J1) .AND. PRESENT(J2) ) THEN
        IF ( J1 < 1 .OR. J2 > IDIM1 ) CALL XIT('W1DFLD',-1)
        J1T=J1
        J2T=J2
      ELSE
        J1T=1
        J2T=IDIM1
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(OVARV(IT)%FLD1D) &
              .AND. TRIM(OVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(OVARV(IT)%FLD1D)
          IF ( ISHAPE(1) == IDIM1 ) THEN
            OVARV(IT)%FLD1D(J1T:J2T)=AVAR(J1T:J2T)
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W1DFLD',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME),' IN LIST OF IO VARIABLES'
        CALL XIT('W1DFLD',-3)
      ENDIF
!
      END SUBROUTINE W1DFLD
      SUBROUTINE W2DFLD(CNAME,AVAR,IDIM1,IDIM2,J1,J2,K1,K2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1,IDIM2
      INTEGER, OPTIONAL :: J1,J2,K1,K2
      INTEGER :: J1T,J2T,K1T,K2T
      INTEGER, DIMENSION(2) :: ISHAPE
!
      IF (       PRESENT(J1) .AND. PRESENT(J2) &
           .AND. PRESENT(K1) .AND. PRESENT(K2) ) THEN
        IF ( J1 < 1 .OR. K1 < 1 .OR. J2 > IDIM1 .OR. K2 > IDIM2 ) &
           CALL XIT('W2DFLD',-1)
        J1T=J1
        J2T=J2
        K1T=K1
        K2T=K2
      ELSE
        J1T=1
        J2T=IDIM1
        K1T=1
        K2T=IDIM2
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(OVARV(IT)%FLD2D) &
              .AND. TRIM(OVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(OVARV(IT)%FLD2D)
          IF ( ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM2 ) THEN
            OVARV(IT)%FLD2D(J1T:J2T,K1T:K2T)=AVAR(J1T:J2T,K1T:K2T)
          ELSE IF ( ISHAPE(1) == IDIM2 .AND. ISHAPE(2) == IDIM1 ) THEN
            DO I1=K1T,K2T
            DO I2=J1T,J2T
              OVARV(IT)%FLD2D(I1,I2)=AVAR(I2,I1)
            ENDDO
            ENDDO
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W2DFLD',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME),' IN LIST OF IO VARIABLES'
        CALL XIT('W2DFLD',-3)
      ENDIF
!
      END SUBROUTINE W2DFLD
      SUBROUTINE W3DFLD(CNAME,AVAR,IDIM1,IDIM2,IDIM3, &
                        J1,J2,K1,K2,L1,L2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3) :: AVAR
      INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2
      INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3
      INTEGER :: J1T,J2T,K1T,K2T,L1T,L2T
      INTEGER, DIMENSION(3) :: ISHAPE
!
      IF (       PRESENT(J1) .AND. PRESENT(J2) &
           .AND. PRESENT(K1) .AND. PRESENT(K2) &
           .AND. PRESENT(L1) .AND. PRESENT(L2) ) THEN
        IF (      J1 < 1 .OR. K1 < 1 .OR. L1 < 1 &
             .OR. J2 > IDIM1 .OR. K2 > IDIM2 .OR. L2 > IDIM3 ) &
           CALL XIT('W3DFLD',-1)
        J1T=J1
        J2T=J2
        K1T=K1
        K2T=K2
        L1T=L1
        L2T=L2
      ELSE
        J1T=1
        J2T=IDIM1
        K1T=1
        K2T=IDIM2
        L1T=1
        L2T=IDIM3
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(OVARV(IT)%FLD3D) &
              .AND. TRIM(OVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(OVARV(IT)%FLD3D)
          IF (       ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM2 &
               .AND. ISHAPE(3) == IDIM3 ) THEN
            OVARV(IT)%FLD3D(J1T:J2T,K1T:K2T,L1T:L2T)= &
                       AVAR(J1T:J2T,K1T:K2T,L1T:L2T)
          ELSE IF (  ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM3 &
               .AND. ISHAPE(3) == IDIM2 ) THEN
            DO I2=K1T,K2T
            DO I3=L1T,L2T
              OVARV(IT)%FLD3D(J1T:J2T,I3,I2)=AVAR(J1T:J2T,I2,I3)
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM2 .AND. ISHAPE(2) == IDIM1 &
               .AND. ISHAPE(3) == IDIM3 ) THEN
            DO I1=J1T,J2T
            DO I2=K1T,K2T
              OVARV(IT)%FLD3D(I2,I1,L1T:L2T)=AVAR(I1,I2,L1T:L2T)
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM2 .AND. ISHAPE(2) == IDIM3 &
               .AND. ISHAPE(3) == IDIM1 ) THEN
            DO I1=J1T,J2T
            DO I2=K1T,K2T
            DO I3=L1T,L2T
              OVARV(IT)%FLD3D(I2,I3,I1)=AVAR(I1,I2,I3)
            ENDDO
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM3 .AND. ISHAPE(2) == IDIM1 &
               .AND. ISHAPE(3) == IDIM2 ) THEN
            DO I1=J1T,J2T
            DO I2=K1T,K2T
            DO I3=L1T,L2T
              OVARV(IT)%FLD3D(I3,I1,I2)=AVAR(I1,I2,I3)
            ENDDO
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM3 .AND. ISHAPE(2) == IDIM2 &
               .AND. ISHAPE(3) == IDIM1 ) THEN
            DO I1=J1T,J2T
            DO I3=L1T,L2T
              OVARV(IT)%FLD3D(I3,K1T:K2T,I1)=AVAR(I1,K1T:K2T,I3)
            ENDDO
            ENDDO
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W3DFLD',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME),' IN LIST OF IO VARIABLES'
        CALL XIT('W3DFLD',-3)
      ENDIF
!
      END SUBROUTINE W3DFLD
      SUBROUTINE W4DFLD(CNAME,AVAR,IDIM1,IDIM2,IDIM3,IDIM4, &
                        J1,J2,K1,K2,L1,L2,M1,M2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3,IDIM4) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3,IDIM4
      INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2,M1,M2
      INTEGER :: J1T,J2T,K1T,K2T,L1T,L2T,M1T,M2T
      INTEGER, DIMENSION(4) :: ISHAPE
!
      IF (       PRESENT(J1) .AND. PRESENT(J2) &
           .AND. PRESENT(K1) .AND. PRESENT(K2) &
           .AND. PRESENT(L1) .AND. PRESENT(L2) &
           .AND. PRESENT(M1) .AND. PRESENT(M2) ) THEN
        IF (      J1 < 1 .OR. K1 < 1 .OR. L1 < 1 .OR. M1 < 1 &
             .OR. J2 > IDIM1 .OR. K2 > IDIM2 .OR. L2 > IDIM3 &
             .OR. M2 > IDIM4 ) &
           CALL XIT('W4DFLD',-1)
        J1T=J1
        J2T=J2
        K1T=K1
        K2T=K2
        L1T=L1
        L2T=L2
        M1T=M1
        M2T=M2
      ELSE
        J1T=1
        J2T=IDIM1
        K1T=1
        K2T=IDIM2
        L1T=1
        L2T=IDIM3
        M1T=1
        M2T=IDIM4
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(OVARV(IT)%FLD4D) &
              .AND. TRIM(OVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(OVARV(IT)%FLD4D)
          IF (       ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM2 &
               .AND. ISHAPE(3) == IDIM3 .AND. ISHAPE(4) == IDIM4 ) THEN
            OVARV(IT)%FLD4D(J1T:J2T,K1T:K2T,L1T:L2T,M1T:M2T)= &
                       AVAR(J1T:J2T,K1T:K2T,L1T:L2T,M1T:M2T)
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W4DFLD',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME),' IN LIST OF IO VARIABLES'
        CALL XIT('W4DFLD',-3)
      ENDIF
!
      END SUBROUTINE W4DFLD
      SUBROUTINE W0DFLDRS(CNAME,AVAR)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN) :: AVAR
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ABS(RVARV(IT)%FLD0D+YNAX) > YSMALLX &
              .AND. TRIM(RVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
          RVARV(IT)%FLD0D=AVAR
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME), &
               ' IN LIST OF RESTART VARIABLES'
        CALL XIT('W0DFLDRS',-1)
      ENDIF
!
      END SUBROUTINE W0DFLDRS
      SUBROUTINE W1DFLDRS(CNAME,AVAR,IDIM1,J1,J2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1
      INTEGER, OPTIONAL :: J1,J2
      INTEGER :: J1T,J2T
      INTEGER, DIMENSION(1) :: ISHAPE
!
      IF ( PRESENT(J1) .AND. PRESENT(J2) ) THEN
        IF ( J1 < 1 .OR. J2 > IDIM1 ) CALL XIT('W1DFLDRS',-1)
        J1T=J1
        J2T=J2
      ELSE
        J1T=1
        J2T=IDIM1
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(RVARV(IT)%FLD1D) &
              .AND. TRIM(RVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(RVARV(IT)%FLD1D)
          IF ( ISHAPE(1) == IDIM1 ) THEN
            RVARV(IT)%FLD1D(J1T:J2T)=AVAR(J1T:J2T)
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W1DFLDRS',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME), &
               ' IN LIST OF RESTART VARIABLES'
        CALL XIT('W1DFLDRS',-3)
      ENDIF
!
      END SUBROUTINE W1DFLDRS
      SUBROUTINE W2DFLDRS(CNAME,AVAR,IDIM1,IDIM2,J1,J2,K1,K2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1,IDIM2
      INTEGER, OPTIONAL :: J1,J2,K1,K2
      INTEGER :: J1T,J2T,K1T,K2T
      INTEGER, DIMENSION(2) :: ISHAPE
!
      IF (       PRESENT(J1) .AND. PRESENT(J2) &
           .AND. PRESENT(K1) .AND. PRESENT(K2) ) THEN
        IF ( J1 < 1 .OR. K1 < 1 .OR. J2 > IDIM1 .OR. K2 > IDIM2 ) &
           CALL XIT('W2DFLDRS',-1)
        J1T=J1
        J2T=J2
        K1T=K1
        K2T=K2
      ELSE
        J1T=1
        J2T=IDIM1
        K1T=1
        K2T=IDIM2
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(RVARV(IT)%FLD2D) &
              .AND. TRIM(RVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(RVARV(IT)%FLD2D)
          IF ( ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM2 ) THEN
            RVARV(IT)%FLD2D(J1T:J2T,K1T:K2T)=AVAR(J1T:J2T,K1T:K2T)
          ELSE IF ( ISHAPE(1) == IDIM2 .AND. ISHAPE(2) == IDIM1 ) THEN
            DO I1=K1T,K2T
            DO I2=J1T,J2T
              RVARV(IT)%FLD2D(I1,I2)=AVAR(I2,I1)
            ENDDO
            ENDDO
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W2DFLDRS',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME), &
               ' IN LIST OF RESTART VARIABLES'
        CALL XIT('W2DFLDRS',-3)
      ENDIF
!
      END SUBROUTINE W2DFLDRS
      SUBROUTINE W3DFLDRS(CNAME,AVAR,IDIM1,IDIM2,IDIM3, &
                          J1,J2,K1,K2,L1,L2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3
      INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2
      INTEGER :: J1T,J2T,K1T,K2T,L1T,L2T
      INTEGER, DIMENSION(3) :: ISHAPE
!
      IF (       PRESENT(J1) .AND. PRESENT(J2) &
           .AND. PRESENT(K1) .AND. PRESENT(K2) &
           .AND. PRESENT(L1) .AND. PRESENT(L2) ) THEN
        IF (      J1 < 1 .OR. K1 < 1 .OR. L1 < 1 &
             .OR. J2 > IDIM1 .OR. K2 > IDIM2 .OR. L2 > IDIM3 ) &
           CALL XIT('W3DFLDRS',-1)
        J1T=J1
        J2T=J2
        K1T=K1
        K2T=K2
        L1T=L1
        L2T=L2
      ELSE
        J1T=1
        J2T=IDIM1
        K1T=1
        K2T=IDIM2
        L1T=1
        L2T=IDIM3
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(RVARV(IT)%FLD3D) &
              .AND. TRIM(RVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(RVARV(IT)%FLD3D)
          IF (       ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM2 &
               .AND. ISHAPE(3) == IDIM3 ) THEN
            RVARV(IT)%FLD3D(J1T:J2T,K1T:K2T,L1T:L2T)= &
                        AVAR(J1T:J2T,K1T:K2T,L1T:L2T)
          ELSE IF (  ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM3 &
               .AND. ISHAPE(3) == IDIM2 ) THEN
            DO I2=K1T,K2T
            DO I3=L1T,L2T
              RVARV(IT)%FLD3D(J1T:J2T,I3,I2)=AVAR(J1T:J2T,I2,I3)
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM2 .AND. ISHAPE(2) == IDIM1 &
               .AND. ISHAPE(3) == IDIM3 ) THEN
            DO I1=J1T,J2T
            DO I2=K1T,K2T
              RVARV(IT)%FLD3D(I2,I1,L1T:L2T)=AVAR(I1,I2,L1T:L2T)
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM2 .AND. ISHAPE(2) == IDIM3 &
               .AND. ISHAPE(3) == IDIM1 ) THEN
            DO I1=J1T,J2T
            DO I2=K1T,K2T
            DO I3=L1T,L2T
              RVARV(IT)%FLD3D(I2,I3,I1)=AVAR(I1,I2,I3)
            ENDDO
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM3 .AND. ISHAPE(2) == IDIM1 &
               .AND. ISHAPE(3) == IDIM2 ) THEN
            DO I1=J1T,J2T
            DO I2=K1T,K2T
            DO I3=L1T,L2T
              RVARV(IT)%FLD3D(I3,I1,I2)=AVAR(I1,I2,I3)
            ENDDO
            ENDDO
            ENDDO
          ELSE IF (  ISHAPE(1) == IDIM3 .AND. ISHAPE(2) == IDIM2 &
               .AND. ISHAPE(3) == IDIM1 ) THEN
            DO I1=J1T,J2T
            DO I3=L1T,L2T
              RVARV(IT)%FLD3D(I3,K1T:K2T,I1)=AVAR(I1,K1T:K2T,I3)
            ENDDO
            ENDDO
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W3DFLDRS',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME), &
               ' IN LIST OF RESTART VARIABLES'
        CALL XIT('W3DFLDRS',-3)
      ENDIF
!
      END SUBROUTINE W3DFLDRS
      SUBROUTINE W4DFLDRS(CNAME,AVAR,IDIM1,IDIM2,IDIM3,IDIM4, &
                          J1,J2,K1,K2,L1,L2,M1,M2)
!
      USE IODAT
!
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
!
      CHARACTER(LEN=*), INTENT(IN) :: CNAME
      REAL, INTENT(IN), DIMENSION(IDIM1,IDIM2,IDIM3,IDIM4) :: AVAR
      INTEGER, INTENT(IN) :: IDIM1,IDIM2,IDIM3,IDIM4
      INTEGER, OPTIONAL :: J1,J2,K1,K2,L1,L2,M1,M2
      INTEGER :: J1T,J2T,K1T,K2T,L1T,L2T,M1T,M2T
      INTEGER, DIMENSION(4) :: ISHAPE
!
      IF (       PRESENT(J1) .AND. PRESENT(J2) &
           .AND. PRESENT(K1) .AND. PRESENT(K2) &
           .AND. PRESENT(L1) .AND. PRESENT(L2) &
           .AND. PRESENT(M1) .AND. PRESENT(M2) ) THEN
        IF (      J1 < 1 .OR. K1 < 1 .OR. L1 < 1 .OR. M1 < 1 &
             .OR. J2 > IDIM1 .OR. K2 > IDIM2 .OR. L2 > IDIM3 &
             .OR. M2 > IDIM4 ) &
           CALL XIT('W4DFLDRS',-1)
        J1T=J1
        J2T=J2
        K1T=K1
        K2T=K2
        L1T=L1
        L2T=L2
        M1T=M1
        M2T=M2
      ELSE
        J1T=1
        J2T=IDIM1
        K1T=1
        K2T=IDIM2
        L1T=1
        L2T=IDIM3
        M1T=1
        M2T=IDIM4
      ENDIF
!
      ICHCK=0
      DO IT=1,ITOT
        IF ( ALLOCATED(RVARV(IT)%FLD4D) &
              .AND. TRIM(RVAR(IT)%NAME) == TRIM(CNAME) ) THEN
          ICHCK=1
!
          ISHAPE=SHAPE(RVARV(IT)%FLD4D)
          IF (       ISHAPE(1) == IDIM1 .AND. ISHAPE(2) == IDIM2 &
               .AND. ISHAPE(3) == IDIM3 .AND. ISHAPE(4) == IDIM4 ) THEN
            RVARV(IT)%FLD4D(J1T:J2T,K1T:K2T,L1T:L2T,M1T:M2T)= &
                        AVAR(J1T:J2T,K1T:K2T,L1T:L2T,M1T:M2T)
          ELSE
            PRINT*,'INCOMPATIBLE DIMENSIONS VARIABLE ',TRIM(CNAME)
            CALL XIT('W4DFLDRS',-2)
          ENDIF
        ENDIF
      ENDDO
      IF ( ICHCK==0 ) THEN
        PRINT*,'NO VARIABLE ',TRIM(CNAME), &
               ' IN LIST OF RESTART VARIABLES'
        CALL XIT('W4DFLDRS',-3)
      ENDIF
!
      END SUBROUTINE W4DFLDRS
      SUBROUTINE WNCDAT(FILE_NAME)
!
      USE IODAT
      USE NETCDF
!
      IMPLICIT NONE
!
      INTEGER :: IS,IT,ND,IV,ICHCK,IDIM,I1,I2

      CHARACTER(LEN=*), INTENT(IN) :: FILE_NAME
      INTEGER :: ncid, fil_varid
      INTEGER, DIMENSION(NDIM) :: lvl_dimid, lvl_varid
      INTEGER, DIMENSION(ITOT) :: var_varid
      INTEGER, DIMENSION(1) :: DIMD1D, CNT1D
      INTEGER, DIMENSION(2) :: DIMD2D, CNT2D
      INTEGER, DIMENSION(3) :: DIMD3D, CNT3D
      INTEGER, DIMENSION(4) :: DIMD4D, CNT4D
!
!     * CREATE OUTPUT FILE.
!
      CALL CHECK (nf90_create(TRIM(FILE_NAME)//'.nc', &
                              nf90_clobber, ncid) )
!
!     * DEFINE THE DIMENSIONS.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGO == 1 ) THEN
          CALL CHECK( nf90_def_dim(ncid, TRIM(DIM(ND)%NAME), &
                                   DIM(ND)%SIZE, lvl_dimid(ND)) )
        ENDIF
      ENDDO
!
!     * DEFINE THE COORDINDATE VARIABLES.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGO == 1 ) THEN
          CALL CHECK( nf90_def_var(ncid, TRIM(DIM(ND)%NAME), &
                                   NF90_REAL, lvl_dimid(ND), &
                                   lvl_varid(ND)) )
        ENDIF
      ENDDO
!
!     * ASSIGN ATTRIBUTES TO COORDINATE VARIABLES.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGO == 1 ) THEN
          CALL CHECK( nf90_put_att(ncid, lvl_varid(ND), "units", &
                                   TRIM(DIM(ND)%UNITS)) )
          CALL CHECK( nf90_put_att(ncid, lvl_varid(ND), "long_name", &
                                    TRIM(DIM(ND)%LNAME)) )
        ENDIF
      ENDDO
!
!      DEFINE THE NETCDF VARIABLES FOR EACH FIELD.
!
      IV=0
      DO IT=1,ITOT
        ICHCK=0
        IF ( ABS(OVARV(IT)%FLD0D+YNAX) > YSMALLX ) THEN
          ICHCK=1
          IV=IV+1
          CALL CHECK( nf90_def_var(ncid,TRIM(OVAR(IT)%NAME), &
                                   NF90_REAL, var_varid(IV)) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD1D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=OVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD1D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(OVAR(IT)%NAME), &
                                   NF90_REAL, DIMD1D, var_varid(IV)) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD2D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=OVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD2D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(OVAR(IT)%NAME), &
                                   NF90_REAL, DIMD2D, var_varid(IV)) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD3D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=OVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD3D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(OVAR(IT)%NAME), &
                                   NF90_REAL, DIMD3D, var_varid(IV)) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD4D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=OVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD4D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(OVAR(IT)%NAME), &
                                   NF90_REAL, DIMD4D, var_varid(IV)) )
        ENDIF
!
!       * ASSIGN ATTRIBUTES TO THE VARIABLE.
!
        IF ( ICHCK == 1 ) THEN
          CALL CHECK( nf90_put_att(ncid, var_varid(IV), "units", &
                                   TRIM(OVAR(IT)%UNITS) ) )
          CALL CHECK( nf90_put_att(ncid, var_varid(IV), "long_name", &
                                   TRIM(OVAR(IT)%LNAME) ) )
          CALL CHECK( nf90_put_att(ncid, var_varid(IV), "_FillValue", &
                                   YNAX) )
        ENDIF
      ENDDO
!
!     * END DEFINE MODE.
!
      CALL CHECK( nf90_enddef(ncid) )
!
!     * WRITE THE LEVEL DATA.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGO == 1 ) THEN
          CALL CHECK( nf90_put_var(ncid, lvl_varid(ND), DIM(ND)%VAL) )
        ENDIF
      ENDDO
!
!     * WRITE DATA FOR EACH FIELD.
!
      IV=0
      DO IT=1,ITOT
        IF ( ABS(OVARV(IT)%FLD0D+YNAX) > YSMALLX ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      OVARV(IT)%FLD0D) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD1D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      OVARV(IT)%FLD1D) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD2D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      OVARV(IT)%FLD2D) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD3D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      OVARV(IT)%FLD3D) )
        ELSE IF ( ALLOCATED(OVARV(IT)%FLD4D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      OVARV(IT)%FLD4D) )
        ENDIF
      ENDDO
!
!     * CLOSE THE FILE.
!
      CALL CHECK( nf90_close(ncid) )
!
      CONTAINS
      SUBROUTINE CHECK(status)
      integer, intent (in) :: status

      if(status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      END SUBROUTINE CHECK
      END SUBROUTINE WNCDAT
      SUBROUTINE RDNCDATRS(FILE_NAME)
!
      USE IODAT
      USE NETCDF
!
      IMPLICIT NONE
!
      INTEGER :: ND,IT,IV
      CHARACTER(LEN=*), INTENT(IN) :: FILE_NAME
      INTEGER :: ncid, fil_varid
      INTEGER, DIMENSION(NDIM) :: lvl_dimid, lvl_varid
      INTEGER, DIMENSION(ITOT) :: var_varid
!
      CALL CHECK( nf90_open(TRIM(FILE_NAME)//'.nc', &
                                        nf90_nowrite, ncid) )
!
!     * ALLOCATE MEMORY.
!
      ALLOCATE(DIMT(NDIM))
!
!     * READ THE DIMENSIONS.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGRS == 1 ) THEN
          CALL CHECK( nf90_inq_dimid(ncid, TRIM(DIM(ND)%NAME), &
                                     lvl_dimid(ND)) )
          CALL CHECK( nf90_inquire_dimension(ncid, lvl_dimid(ND), &
                                 len=DIMT(ND)%SIZE) )
          IF ( DIMT(ND)%SIZE /= DIM(ND)%SIZE ) THEN
            PRINT*,'CONFLICTING FIELD DIMENSION ',TRIM(DIM(ND)%NAME)
            CALL XIT('RDNCDATRS',-1)
          ENDIF
        ENDIF
      ENDDO
!
!      FIND AND READ FIELDS.
!
      IV=0
      DO IT=1,ITOT
        IF ( ABS(RVARV(IT)%FLD0D+YNAX) > YSMALLX ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(RVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     RVARV(IT)%FLD0D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD1D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(RVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     RVARV(IT)%FLD1D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD2D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(RVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     RVARV(IT)%FLD2D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD3D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(RVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     RVARV(IT)%FLD3D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD4D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(RVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     RVARV(IT)%FLD4D) )
        ENDIF
      ENDDO
!
!     * DEALLOCATION.
!
      DEALLOCATE(DIMT)
!
      CONTAINS
      SUBROUTINE CHECK(status)
      integer, intent (in) :: status

      if(status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      END SUBROUTINE CHECK
      END SUBROUTINE RDNCDATRS
      SUBROUTINE RDNCDAT(FILE_NAME)
!
      USE IODAT
      USE NETCDF
!
      IMPLICIT NONE
!
      INTEGER :: ND,IT,IV
      CHARACTER(LEN=*), INTENT(IN) :: FILE_NAME
      INTEGER :: ncid, fil_varid
      INTEGER, DIMENSION(NDIM) :: lvl_dimid, lvl_varid
      INTEGER, DIMENSION(ITOT) :: var_varid
!
      CALL CHECK( nf90_open(TRIM(FILE_NAME)//'.nc', &
                                        nf90_nowrite, ncid) )
!
!     * ALLOCATE MEMORY.
!
      ALLOCATE(DIMT(NDIM))
!
!     * READ THE DIMENSIONS.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGI == 1 ) THEN
          CALL CHECK( nf90_inq_dimid(ncid, TRIM(DIM(ND)%NAME), &
                                     lvl_dimid(ND)) )
          CALL CHECK( nf90_inquire_dimension(ncid, lvl_dimid(ND), &
                                 len=DIMT(ND)%SIZE) )
          IF ( DIMT(ND)%SIZE /= DIM(ND)%SIZE ) THEN
            PRINT*,'CONFLICTING FIELD DIMENSION ',TRIM(DIM(ND)%NAME)
            CALL XIT('RDNCDATRS',-2)
          ENDIF
        ENDIF
      ENDDO
!
!      FIND AND READ FIELDS.
!
      IV=0
      DO IT=1,ITOT
        IF ( ABS(IVARV(IT)%FLD0D+YNAX) > YSMALLX ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(IVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     IVARV(IT)%FLD0D) )
        ELSE IF ( ALLOCATED(IVARV(IT)%FLD1D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(IVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     IVARV(IT)%FLD1D) )
        ELSE IF ( ALLOCATED(IVARV(IT)%FLD2D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(IVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     IVARV(IT)%FLD2D) )
        ELSE IF ( ALLOCATED(IVARV(IT)%FLD3D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(IVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     IVARV(IT)%FLD3D) )
        ELSE IF ( ALLOCATED(IVARV(IT)%FLD4D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_inq_varid(ncid,TRIM(IVAR(IT)%NAME), &
                                     var_varid(IV)) )
          CALL CHECK( nf90_get_var(ncid, var_varid(IV), &
                                     IVARV(IT)%FLD4D) )
        ENDIF
      ENDDO
!
!     * DEALLOCATION.
!
      DEALLOCATE(DIMT)
!
      CONTAINS
      SUBROUTINE CHECK(status)
      integer, intent (in) :: status

      if(status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      END SUBROUTINE CHECK
      END SUBROUTINE RDNCDAT
      SUBROUTINE WNCDATRS(FILE_NAME)
!
      USE IODAT
      USE NETCDF
!
      IMPLICIT NONE
!
      INTEGER :: IS,IT,ND,IV,ICHCK,IDIM

      CHARACTER(LEN=*), INTENT(IN) :: FILE_NAME
      INTEGER :: ncid, fil_varid
      INTEGER, DIMENSION(NDIM) :: lvl_dimid, lvl_varid
      INTEGER, DIMENSION(ITOT) :: var_varid
      INTEGER, DIMENSION(1) :: DIMD1D, CNT1D
      INTEGER, DIMENSION(2) :: DIMD2D, CNT2D
      INTEGER, DIMENSION(3) :: DIMD3D, CNT3D
      INTEGER, DIMENSION(4) :: DIMD4D, CNT4D
!
!     * CREATE OUTPUT FILE.
!
      CALL CHECK (nf90_create(TRIM(FILE_NAME)//'.nc', &
                              nf90_clobber, ncid) )
!
!     * DEFINE THE DIMENSIONS.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGRS == 1 ) THEN
          CALL CHECK( nf90_def_dim(ncid, TRIM(DIM(ND)%NAME), &
                                   DIM(ND)%SIZE, lvl_dimid(ND)) )
        ENDIF
      ENDDO
!
!     * DEFINE THE COORDINDATE VARIABLES.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGRS == 1 ) THEN
          CALL CHECK( nf90_def_var(ncid, TRIM(DIM(ND)%NAME), &
                                   NF90_REAL, lvl_dimid(ND), &
                                   lvl_varid(ND)) )
        ENDIF
      ENDDO
!
!     * ASSIGN ATTRIBUTES TO COORDINATE VARIABLES.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGRS == 1 ) THEN
          CALL CHECK( nf90_put_att(ncid, lvl_varid(ND), "units", &
                                   TRIM(DIM(ND)%UNITS)) )
          CALL CHECK( nf90_put_att(ncid, lvl_varid(ND), "long_name", &
                                    TRIM(DIM(ND)%LNAME)) )
        ENDIF
      ENDDO
!
!      DEFINE THE NETCDF VARIABLES FOR EACH FIELD.
!
      IV=0
      DO IT=1,ITOT
        ICHCK=0
        IF ( ABS(RVARV(IT)%FLD0D+YNAX) > YSMALLX ) THEN
          ICHCK=1
          IV=IV+1
          CALL CHECK( nf90_def_var(ncid,TRIM(RVAR(IT)%NAME), &
                                   NF90_REAL, var_varid(IV)) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD1D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=RVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD1D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(RVAR(IT)%NAME), &
                                   NF90_REAL, DIMD1D, var_varid(IV)) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD2D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=RVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD2D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(RVAR(IT)%NAME), &
                                   NF90_REAL, DIMD2D, var_varid(IV)) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD3D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=RVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD3D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(RVAR(IT)%NAME), &
                                   NF90_REAL, DIMD3D, var_varid(IV)) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD4D) ) THEN
          ICHCK=1
          IV=IV+1
          IDIM=0
          DO IS=1,ISMX
            CTMP=RVAR(IT)%DIM(IS)
            IF ( CTMP /= CNA ) THEN
              IDIM=IDIM+1
              DO ND=1,NDIM
                IF ( TRIM(CTMP) == TRIM(DIM(ND)%NAME) ) THEN
                  DIMD4D(IDIM)=lvl_varid(ND)
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          CALL CHECK( nf90_def_var(ncid,TRIM(RVAR(IT)%NAME), &
                                   NF90_REAL, DIMD4D, var_varid(IV)) )
        ENDIF
!
!       * ASSIGN ATTRIBUTES TO THE VARIABLE.
!
        IF ( ICHCK == 1 ) THEN
          CALL CHECK( nf90_put_att(ncid, var_varid(IV), "units", &
                                   TRIM(RVAR(IT)%UNITS) ) )
          CALL CHECK( nf90_put_att(ncid, var_varid(IV), "long_name", &
                                   TRIM(RVAR(IT)%LNAME) ) )
          CALL CHECK( nf90_put_att(ncid, var_varid(IV), "_FillValue", &
                                   YNAX) )
        ENDIF
      ENDDO
!
!     * END DEFINE MODE.
!
      CALL CHECK( nf90_enddef(ncid) )
!
!     * WRITE THE LEVEL DATA.
!
      DO ND=1,NDIM
        IF ( DIM(ND)%FLGRS == 1 ) THEN
          CALL CHECK( nf90_put_var(ncid, lvl_varid(ND), DIM(ND)%VAL) )
        ENDIF
      ENDDO
!
!     * WRITE DATA FOR EACH FIELD.
!
      IV=0
      DO IT=1,ITOT
        IF ( ABS(RVARV(IT)%FLD0D+YNAX) > YSMALLX ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      RVARV(IT)%FLD0D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD1D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      RVARV(IT)%FLD1D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD2D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      RVARV(IT)%FLD2D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD3D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      RVARV(IT)%FLD3D) )
        ELSE IF ( ALLOCATED(RVARV(IT)%FLD4D) ) THEN
          IV=IV+1
          CALL CHECK( nf90_put_var(ncid, var_varid(IV), &
                      RVARV(IT)%FLD4D) )
        ENDIF
      ENDDO
!
!     * CLOSE THE FILE.
!
      CALL CHECK( nf90_close(ncid) )
!
      CONTAINS
      SUBROUTINE CHECK(status)
      integer, intent (in) :: status

      if(status /= nf90_noerr) then
        print *, trim(nf90_strerror(status))
        stop 2
      end if
      END SUBROUTINE CHECK
      END SUBROUTINE WNCDATRS
      SUBROUTINE CHKIO
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     CHECKS AND TRIMS MODEL INPUT.
!
!     HISTORY:
!     --------
!     * FEB 12/2010 - K.VONSALZEN   ADD NEW PARAMETERS.
!     * SEP 14/2007 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE PSIZES
      USE RUNINFO
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
!
!---------------------------------------------------------------------
!     * CHECK PARAMETER RANGES.
!
      ILENG=LEN_TRIM(MODL%RUNNAME)
      IF ( ILENG == 0 .OR. ILENG > IMAXL ) CALL XIT('CHKIO',-1)
      IF ( MODL%PLEV < 1 ) CALL XIT('CHKIO',-2)
      IF ( MODL%DZSFC <= 0. ) CALL XIT('CHKIO',-3)
      IF ( MODL%DT <= 0. ) CALL XIT('CHKIO',-5)
      IF ( AIR%ZHI < 0. )  CALL XIT('CHKIO',-6)
      IF ( AIR%TEMPI <= 273.15-5. .OR. AIR%TEMPI >= 323. ) &
                           CALL XIT('CHKIO',-7)
      IF ( AIR%PRESI <= 30000. .OR. AIR%PRESI >= 110000. ) &
                           CALL XIT('CHKIO',-8)
      IF ( AIR%SVICLR < -1. .OR. AIR%SVICLR > 0.3 ) &
                           CALL XIT('CHKIO',-9)
      IF ( AIR%NPER < 0 .OR. AIR%NPER > NPERMX ) &
                           CALL XIT('CHKIO',-10)
      DO NC=1,AIR%NPER
        IF ( ABS(AIR%DRV(NC)) > 1.E-09 &
                                .OR. ABS(AIR%DTA(NC)) > 1.E-09 ) THEN
          IF ( AIR%LVBOT(NC) > ILEV .OR. AIR%LVTOP(NC) < 1 ) &
                           CALL XIT('CHKIO',-12)
          IF ( AIR%LVBOT(NC) < AIR%LVTOP(NC) ) &
                           CALL XIT('CHKIO',-13)
          IF ( AIR%PERON(NC) > AIR%PEROFF(NC) .OR. AIR%PERON(NC) < 1 &
             .OR. AIR%PEROFF(NC) > MODL%NTSTP ) &
                           CALL XIT('CHKIO',-14)
        ENDIF
        IF ( AIR%CLDF(NC) > 1. ) &
                           CALL XIT('CHKIO',-15)
        IF ( AIR%CLDF(NC) > 0. ) THEN
          IF ( AIR%SVICLD(NC) < -1. .OR. AIR%SVICLD(NC) > 0.3 ) &
                           CALL XIT('CHKIO',-16)
          IF ( AIR%LVBOT(NC) > ILEV .OR. AIR%LVTOP(NC) < 1 ) &
                           CALL XIT('CHKIO',-17)
          IF ( AIR%LVBOT(NC) < AIR%LVTOP(NC) ) &
                           CALL XIT('CHKIO',-18)
          IF ( AIR%PERON(NC) > AIR%PEROFF(NC) .OR. AIR%PERON(NC) < 1 &
             .OR. AIR%PEROFF(NC) > MODL%NTSTP ) &
                           CALL XIT('CHKIO',-19)
        ENDIF
        IF ( ABS(AIR%DTG(NC)) > 1.E-09 ) THEN
          IF ( AIR%DTGON(NC) > AIR%DTGOFF(NC) .OR. AIR%DTGON(NC) < 1 &
             .OR. AIR%DTGOFF(NC) > MODL%NTSTP ) &
                           CALL XIT('CHKIO',-20)
        ENDIF
      ENDDO
!
      END SUBROUTINE CHKIO
      subroutine vexp(xout,xin,nin)
!======================================================================= &
! vec or exponential. substitute by appropriate function on supercomputer.
!=======================================================================
      USE FPDEFR
      integer :: nin
      real(R8), dimension(nin) :: xout,xin
!
      if ( kdbl ) then
        xout(1:nin) = EXP(xin(1:nin))
      else
        xout(1:nin) =                                                  &!PROC-DEPEND
                      EXP(xin(1:nin))
      endif
!
      end subroutine vexp
      subroutine vlog(xout,xin,nin)
!======================================================================= &
! vec or log. substitute by appropriate function on supercomputer.
!=======================================================================
      USE FPDEFR
      integer :: nin
      real(R8), dimension(nin) :: xout,xin
!
      if ( kdbl ) then
        xout(1:nin) = LOG(xin(1:nin))
      else
        xout(1:nin) =                                                  &!PROC-DEPEND
                      LOG(xin(1:nin))
      endif
!
      end subroutine vlog
      subroutine vsqrt(xout,xin,nin)
!======================================================================= &
! vec or square root, substitute by appropriate function on supercomputer.
!=======================================================================
      USE FPDEFR
      integer :: nin
      real(R8), dimension(nin) :: xout,xin
!
      if ( kdbl ) then
        xout(1:nin) = SQRT(xin(1:nin))
      else
        xout(1:nin) =                                                  &!PROC-DEPEND
                      SQRT(xin(1:nin))
      endif
!
      end subroutine vsqrt
      subroutine vpow(xout,xin,yin,nin)
!======================================================================= &
! vec or power. substitute by appropriate function on supercomputer.
!=======================================================================
      USE FPDEFR
      integer ::  nin
      real(R8), intent(in), dimension(nin) :: xin, yin
      real(R8), intent(out), dimension(nin) :: xout
!
      xout = xin**yin
!
      end subroutine vpow
      subroutine vsexp(xout,xin,nin)
!======================================================================= &
! vec or exponential. substitute by appropriate function on supercomputer.
!=======================================================================
      integer :: nin
      real, dimension(nin) :: xout,xin
!
      xout(1:nin) = EXP(xin(1:nin))
!
      end subroutine vsexp
      subroutine vslog(xout,xin,nin)
!======================================================================= &
! vec or log. substitute by appropriate function on supercomputer.
!=======================================================================
      integer :: nin
      real, dimension(nin) :: xout,xin
!
      xout(1:nin) = LOG(xin(1:nin))
!
      end subroutine vslog
      subroutine vssqrt(xout,xin,nin)
!======================================================================= &
! vec or square root. substitute by appropriate function on supercomputer.
!=======================================================================
      integer :: nin
      real, dimension(nin) :: xout,xin
!
      xout(1:nin) = SQRT(xin(1:nin))
!
      end subroutine vssqrt
      subroutine vspow(xout,xin,yin,nin)
!======================================================================= &
! vec or power. substitute by appropriate function on supercomputer.
!=======================================================================
      integer ::  nin
      real, intent(in), dimension(nin) :: xin, yin
      real, intent(out), dimension(nin) :: xout
!
      xout = xin**yin
!
      end subroutine vspow
      SUBROUTINE XIT(NAME,N)
!
!     * OCT 01/92 - E.CHAN. (CHANGE STOP 1 TO STOP)
!     * JUN 10/91 - E.CHAN. (TRANSLATE HOLLERITH LITERALS AND
!     *                      DIMENSION STRINGS)
!
!     * OCT 10/78 - J.D.HENDERSON.
!     * TERMINATES A PROGRAM BY PRINTING THE PROGRAM NAME AND
!     * A LINE ACROSS THE PAGE FOLLOWED BY A NUMBER N.
!
!     * N.GE.0 IS FOR A NORMAL END. THE LINE IS DASHED.
!     * NORMAL ENDS TERMINATE WITH   STOP.
!
!     * N.LT.0 IS FOR AN ABNORMAL END. THE LINE IS DOTTED.
!     * IF N IS LESS THAN -100 THE PROGRAM SIMPLY TERMINATES.
!     * OTHERWISE IF N IS LESS THAN ZERO THE PROGRAM ABORTS.
!
      IMPLICIT REAL (A-H,O-Z), &
      INTEGER (I-N)
      CHARACTER*(*) NAME
      CHARACTER*8   NAME8, DASH, STAR
!
      DATA DASH /'--------'/, STAR /'********'/
!---------------------------------------------------------------------
!
      NAME8 = NAME
      IF(N.GE.0) WRITE(6,6010) DASH,NAME8,(DASH,I=1,9),N
!
      IF(N.LT.0) WRITE(6,6010) STAR,NAME8,(STAR,I=1,9),N
!
      IF ( N.GE.0 .OR. N.LT.-100 ) THEN
        STOP
      ELSE
        CALL ABORT
      ENDIF
!
!---------------------------------------------------------------------
 6010 FORMAT('0',A8,'  END  ',A8,9A8,I8)
      END
      SUBROUTINE WRN(NAME,N)
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     PRINTS OUT WARNING MESSAGE.
!
!     HISTORY:
!     --------
!     * APR 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
      CHARACTER*(*) NAME
      CHARACTER*4   DASH, STAR
      CHARACTER*8   NAME8
!
      DATA DASH /'----'/, STAR /'****'/
!---------------------------------------------------------------------
!
      NAME8 = NAME
      IF(N.GE.0) WRITE(6,6010) (DASH,I=1,2),NAME8,(DASH,I=1,17),N
!
      IF(N.LT.0) WRITE(6,6010) (STAR,I=1,2),NAME8,(STAR,I=1,17),N
!
!---------------------------------------------------------------------
 6010 FORMAT('0',2A4,'  WARNING  ',A8,17A4,I8)
!
      END SUBROUTINE WRN
