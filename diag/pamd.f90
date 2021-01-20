!>\file 
!>\brief Diagnostic aerosol parameters for radiation and other model
!>       components external to PAM 
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE PAMD(TRAC,TA,RHA,PHA,SSLD,RESS,VESS,MDLD,REMD,VEMD, &
                      BCLD,REBC,VEBC,OCLD,REOC,VEOC,AMLD,REAM,VEAM, &
                      FR1,FR2,SO4LDI,RESO4I,VESO4I,FR1SO4I,FR2SO4I, &
                      BCLDI,REBCI,VEBCI,FR1BCI,FR2BCI,OCLDI, &
                      REOCI,VEOCI,FR1OCI,FR2OCI,PM2P5,PM10,PM2P5D,PM10D, &
                      DPA,CLDA,RMUA,TNSS,TNMD,TNIA,TMSS,TMMD,TMOC, &
                      TMBC,TMSP,SNSS,SNMD,SNIA,SMSS,SMMD,SMOC,SMBC, &
                      SMSP,SIWH,SEWH,SDNU,SDMA,SDAC,SDCO,SSSN,SMDN, &
                      SIAN,SSSM,SMDM,SEWM,SSUM,SOCM,SBCM,SIWM,SDVL, &
                      LEVA,ILGA,IRFRC)
!
      USE SDPARM, ONLY : AEXTF,AINTF,IBCS,IINBC,IINOC,IINSO4,IOCS, &
                         ISAEXT,ISAINT, &
                         ISINTBC,ISINTOC,ISINTSO4,ISO4S,ITBC,ITOC,ITSO4, &
                         KEXT,KEXTBC,KEXTMD,KEXTOC,KEXTSS, &
                         KINT,KINTBC,KINTOC,KINTSO4, &
                         NTRACT,PEDPHIS,PEDRYRC,PEPHISS,PIDPHIS,PIDRYRC,PIPHISS, & 
                         SEXTF,YNA
      USE SDPHYS, ONLY : GRAV,RGAS
      USE COMPAR, ONLY : ISDIAG,ISDNUM,KXTRA1,KXTRA2
!
      IMPLICIT NONE
!
!     * PAM INPUT VARIABLES.
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN), DIMENSION(ILGA) :: CLDA !< cloud fraction
      REAL, INTENT(IN), DIMENSION(ILGA) :: RMUA !< Solar zenith angle
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: TA !< Air temperature \f$[K]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHA !< !< Relative humidity for clear sky conditions
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: DPA !< Difference in air pressure between bottom and top of grid cell \f$[Pa]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: PHA !< !< Pressure \f$[Pa]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,NTRACT) :: TRAC !< Tracer array
!
!     * PAM OUTPUT VARIABLES.
!
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: SSLD !< Sea salt aerosol mass loading for each layer
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RESS !< Sea salt effective radius
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VESS !< Sea salt effective variance
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: MDLD !< Dust aerosol mass loading for each layer
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: REMD !< Dust effective radius
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VEMD !< Dust effective variance
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: AMLD !< Sulfate aerosol mass loading for each layer
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: REAM !< Sulfate effective radius
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VEAM !< Sulfate carbon effective variance
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: BCLD !< Black carbon aerosol mass loading for each layer
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: REBC !< Black carbon effective radius
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VEBC !< Black carbon effective variance
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: OCLD !< Organic carbon aerosol mass loading for each layer
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: REOC !< Organic carbon effective radius
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VEOC !< Organic carbon effective variance
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR1 !< Mass fraction 1
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR2 !< Mass fraction 2
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: SO4LDI !< Load of sulphate in internally mixed aerosol  
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RESO4I !< Effective radius of sulphate in internally mixed aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VESO4I !< Effective variance of sulphate in internally mixed aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR1SO4I !< Mass fraction 1 for internally mixed sulphate
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR2SO4I !< Mass fraction 2 for internally mixed sulphate
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: BCLDI !< Load of black carbon in internally mixed aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: REBCI !< Effective radius of black carbon in internally mixed aerosol 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VEBCI !< Effective variance of black carbon in internally mixed aerosol 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR1BCI !< Mass fraction 1 for internally mixed black carbon
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR2BCI !< Mass fraction 2 for internally mixed black carbon
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: OCLDI !< Load of organic carbon in internally mixed aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: REOCI !< Effective radius of organic carbon in internally mixed aerosol 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: VEOCI !< Effective variance of organic carbon in internally mixed aerosol 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR1OCI !< Mass fraction 1 for internally mixed organic carbon
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: FR2OCI !< Mass fraction 2 for internally mixed organic carbon
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,KEXT+KINT) :: PM2P5 !< PM2.5 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,KEXT+KINT) :: PM10 !< PM10
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,KEXT+KINT) :: PM2P5D !< PM2.5 dry
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,KEXT+KINT) :: PM10D !< PM10 dry
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SDNU 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SDMA 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SDAC 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SDCO 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SSSN 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SMDN 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SIAN 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SSSM 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SMDM 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SEWM 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SSUM 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SOCM 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SBCM 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDNUM) :: SIWM 
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TNMD
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TNIA
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TMSS
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TNSS
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TMMD 
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TMOC 
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TMBC
      REAL, INTENT(OUT), DIMENSION(ILGA)        :: TMSP
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SNSS
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SNMD
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SNIA
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SMSS
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SMMD 
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SMOC 
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SMBC
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SMSP
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SIWH
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDNUM) :: SEWH
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: SDVL
!
!     * WORK ARRAYS.
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDPHI0,PEPHIS0,PEDDN, &
                                             PEWETRC, &
                                             PIDPHI0,PIPHIS0,PIDDN, &
                                             PIWETRC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEN0,PEPHI0,PEPSI,PENUM, &
                                             PEMAS, &
                                             PIN0,PIPHI0,PIPSI,PINUM, &
                                             PIMAS
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PIDM,PIDN,TIDDN,TIN0, &
                                             TIPHI0,TIPSI,TIWETRC, &
                                             TINUM,TIMAS
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PEFRC,PIFRC,PIDF,TIFRC
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PERE,PEVE,PELOAD
      REAL, ALLOCATABLE, DIMENSION(:,:)   :: PIRE,PIVE,PILOAD
      REAL, ALLOCATABLE, DIMENSION(:,:) :: VITRM,DIRSMN,DIRSN, &
                                           DIRSMS
      REAL, ALLOCATABLE, DIMENSION(:,:)     :: RHOA,RHAT
      REAL, ALLOCATABLE, DIMENSION(:,:)     :: VVOL
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: FNUMO,FMASO
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:)   :: FMASS,FMASSD
      REAL, ALLOCATABLE, DIMENSION(:)   :: RADC
      CHARACTER(LEN=70) :: CNAME
      INTEGER :: IS, KX, IST, IMLIN, ISD, L, IL, IRFRC, IERR, ISPM, IKF, KXX
      REAL :: XRTMP, RADS, RADE, DRX
!
!-----------------------------------------------------------------------
!     * ALLOCATE MEMORY FOR PLA SECTION SIZE PARAMETER ARRAYS.
!
      ALLOCATE(VITRM(ILGA,LEVA))
      ALLOCATE(DIRSMN(ILGA,LEVA))
      ALLOCATE(DIRSN(ILGA,LEVA))
      ALLOCATE(DIRSMS(ILGA,LEVA))
      ALLOCATE(RHOA(ILGA,LEVA))
      ALLOCATE(RHAT(ILGA,LEVA))
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEPHIS0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDPHI0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDDN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEN0   (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPHI0 (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPSI  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEWETRC(ILGA,LEVA,ISAEXT))
        ALLOCATE(PENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMAS  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEFRC  (ILGA,LEVA,ISAEXT,KEXT))
        ALLOCATE(PERE   (ILGA,LEVA,KEXT))
        ALLOCATE(PEVE   (ILGA,LEVA,KEXT))
        ALLOCATE(PELOAD (ILGA,LEVA,KEXT))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIPHIS0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDPHI0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIWETRC(ILGA,LEVA,ISAINT))
        ALLOCATE(PINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRC  (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIRE   (ILGA,LEVA))
        ALLOCATE(PIVE   (ILGA,LEVA))
        ALLOCATE(PILOAD (ILGA,LEVA))
        ALLOCATE(PIDM   (ILGA,LEVA,ISAINT))
        ALLOCATE(PIDN   (ILGA,LEVA,ISAINT))
        ALLOCATE(PIDF   (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(TIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(TIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(TIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(TIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(TIWETRC(ILGA,LEVA,ISAINT))
        ALLOCATE(TINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(TIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(TIFRC  (ILGA,LEVA,ISAINT,KINT))
      ENDIF
!
!-----------------------------------------------------------------------
!     * AEROSOL SIZE INFORMATION.
!
      DO IS=1,ISAEXT
        PEDPHI0(:,:,IS)=PEDPHIS(IS)
        PEPHIS0(:,:,IS)=PEPHISS(IS)
      ENDDO
      DO IS=1,ISAINT
        PIDPHI0(:,:,IS)=PIDPHIS(IS)
        PIPHIS0(:,:,IS)=PIPHISS(IS)
      ENDDO
!
!     * DRY PARTICLE DENSITIES FOR EXTERNALLY MIXED AEROSOL TYPES.
!
      DO IS=1,ISAEXT
        KX=SEXTF%ISAER(IS)%ITYP
        PEDDN  (:,:,IS)=AEXTF%TP(KX)%DENS
      ENDDO
!
!     * INITIALIZE DRY PARTICLE DENSITIES FOR INTERNALLY MIXED
!     * AEROSOL TYPES. THE DENSITIES ARE LATER CALCULATED AS A
!     * FUNCTION OF AEROSOL MASS.
!
      DO IS=1,ISAINT
        PIDDN  (:,:,IS)=YNA
      ENDDO
!
!     * METEOROLOGICAL VARIABLES FOR PLA CALCULATIONS.
!
      RHOA=PHA/(RGAS*TA)
!
!-----------------------------------------------------------------------
!     EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
!     TRACER ARRAYS IN THE GCM. CALCULATE TOTAL MASS AND MASS FRACTIONS
!     FOR INTERNALLY MIXED TYPES OF AEROSOL.
!
      CALL TRC2NM (TRAC,PENUM,PEMAS,PINUM,PIMAS,PIFRC,ILGA,LEVA)
!
!
!     SET AEROSOL SPECIES MASS FRACTION FOR EXTERNALLY MIXED AEROSOL TO 1
!
      IF ( ISAEXT > 0 ) THEN
        PEFRC=0.
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          PEFRC(:,:,IS,KX)=1.
        ENDDO
      ENDIF


!
!-----------------------------------------------------------------------
!     UPDATE DENSITY (INTERNAL MIXTURE) AND PLA PARAMETERS.
!
      CALL NM2PAR (PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0,PIN0,PIPHI0, &
                   PIPSI,PIPHIS0,PIDPHI0,PIDDN,PENUM,PEMAS,PEDDN, &
                   PINUM,PIMAS,PIFRC,ILGA,LEVA)
!
!-----------------------------------------------------------------------
!     * AEROSOL RADIATIVE PROPERTIES FOR EXTERNALLY MIXED AEROSOL SPECIES.
!
      IF ( KEXT > 0 ) THEN
        DO IS=1,ISAEXT
          PEWETRC(:,:,IS)=PEDRYRC(IS)
        ENDDO
        CALL RADPARE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                     PEWETRC,PEDDN,PERE,PEVE,PELOAD, &
                     ILGA,LEVA)
      ENDIF
      SSLD=0.
      RESS=0.
      VESS=0.
      IF ( KEXTSS > 0 ) THEN
        SSLD=PELOAD(:,:,KEXTSS)
!!!!
! id  oaerrad
!        SSLD=0.
        RESS=PERE(:,:,KEXTSS)
        VESS=PEVE(:,:,KEXTSS)
      ENDIF
      MDLD=0.
      REMD=0.
      VEMD=0.
      IF ( KEXTMD > 0 ) THEN
        MDLD=PELOAD(:,:,KEXTMD)
!!!!
! id  oaerrad
!        MDLD=0.
        REMD=PERE(:,:,KEXTMD)
        VEMD=PEVE(:,:,KEXTMD)
      ENDIF
      BCLD=0.
      REBC=0.
      VEBC=0.
      IF ( KEXTBC > 0 ) THEN
        BCLD=PELOAD(:,:,KEXTBC)
!!!!
! id  oaerrad
!        BCLD=0.
        REBC=PERE(:,:,KEXTBC)
        VEBC=PEVE(:,:,KEXTBC)
      ENDIF
      OCLD=0.
      REOC=0.
      VEOC=0.
      IF ( KEXTOC > 0 ) THEN
        OCLD=PELOAD(:,:,KEXTOC)
!!!!
! id  oaerrad
!        OCLD=0.
        REOC=PERE(:,:,KEXTOC)
        VEOC=PEVE(:,:,KEXTOC)
      ENDIF
!
!-----------------------------------------------------------------------
!     * AEROSOL RADIATIVE PROPERTIES FOR INTERNALLY MIXED AEROSOL SPECIES.
!
      FR1=1.
      FR2=0.
      IF ( KINT > 0 ) THEN
        DO IS=1,ISAINT
          PIWETRC(:,:,IS)=PIDRYRC(IS)
        ENDDO
        CALL RADPARI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0, &
                     PIWETRC,PIDDN,PIRE,PIVE,PILOAD, &
                     PIFRC,FR1,FR2,ILGA,LEVA)
      ENDIF
      AMLD=0.
      REAM=0.
      VEAM=0.
      IF ( KINT > 0 ) THEN
        AMLD=PILOAD
!!!!
! id  oaerrad
!        AMLD=0.
        REAM=PIRE
        VEAM=PIVE
      ENDIF
!
!-----------------------------------------------------------------------
!     * SIZE DISTRIBUTIONS FOR INTERNALLY MIXED AEROSOL WITH
!     * COMPONENTS REMOVED (FOR CALCULATION OF RADIATIVE FORCINGS).
!
      SO4LDI=0.
      RESO4I=0.
      VESO4I=0.
      FR1SO4I=0.
      FR2SO4I=0.
      OCLDI=0.
      REOCI=0.
      VEOCI=0.
      FR1OCI=0.
      FR2OCI=0.
      BCLDI=0.
      REBCI=0.
      VEBCI=0.
      FR1BCI=0.
      FR2BCI=0.
      IF ( IRFRC == 1 ) THEN
        IF ( KINTSO4 > 0 ) THEN
          CALL EXTAC (PIDN,PIDM,PIDF,DIRSMN,DIRSN,DIRSMS, &
                      PIMAS,PINUM,PIN0,PIPHI0,PIPSI,PIDDN,PIFRC, &
                      IINSO4,ITSO4,KINTSO4,ISINTSO4,ISO4S,ILGA,LEVA, &
                      IERR)
          TINUM=MAX(PINUM+PIDN,0.)
          TIMAS=MAX(PIMAS+PIDM,0.)
          TIFRC=MAX(PIFRC+PIDF,0.)
          CALL NM2PARI(TIN0,TIPHI0,TIPSI,PIPHIS0,PIDPHI0,TIDDN, &
                       TINUM,TIMAS,TIFRC,ILGA,LEVA)
          DO IS=1,ISAINT
            TIWETRC(:,:,IS)=PIDRYRC(IS)
          ENDDO
          CALL RADPARI(TINUM,TIMAS,TIN0,TIPHI0,TIPSI,PIPHIS0,PIDPHI0, &
                       TIWETRC,TIDDN,RESO4I,VESO4I,SO4LDI, &
                       TIFRC,FR1SO4I,FR2SO4I,ILGA,LEVA)
        ENDIF
        IF ( KINTOC > 0 ) THEN
          CALL EXTAC (PIDN,PIDM,PIDF,DIRSMN,DIRSN,DIRSMS, &
                      PIMAS,PINUM,PIN0,PIPHI0,PIPSI,PIDDN,PIFRC, &
                      IINOC,ITOC,KINTOC,ISINTOC,IOCS,ILGA,LEVA, &
                      IERR)
          TINUM=MAX(PINUM+PIDN,0.)
          TIMAS=MAX(PIMAS+PIDM,0.)
          TIFRC=MAX(PIFRC+PIDF,0.)
          CALL NM2PARI(TIN0,TIPHI0,TIPSI,PIPHIS0,PIDPHI0,TIDDN, &
                       TINUM,TIMAS,TIFRC,ILGA,LEVA)
          DO IS=1,ISAINT
            TIWETRC(:,:,IS)=PIDRYRC(IS)
          ENDDO
          CALL RADPARI(TINUM,TIMAS,TIN0,TIPHI0,TIPSI,PIPHIS0,PIDPHI0, &
                       TIWETRC,TIDDN,REOCI,VEOCI,OCLDI, &
                       TIFRC,FR1OCI,FR2OCI,ILGA,LEVA)
        ENDIF
        IF ( KINTBC > 0 ) THEN
          CALL EXTAC (PIDN,PIDM,PIDF,DIRSMN,DIRSN,DIRSMS, &
                      PIMAS,PINUM,PIN0,PIPHI0,PIPSI,PIDDN,PIFRC, &
                      IINBC,ITBC,KINTBC,ISINTBC,IBCS,ILGA,LEVA, &
                      IERR)
          TINUM=MAX(PINUM+PIDN,0.)
          TIMAS=MAX(PIMAS+PIDM,0.)
          TIFRC=MAX(PIFRC+PIDF,0.)
          CALL NM2PARI(TIN0,TIPHI0,TIPSI,PIPHIS0,PIDPHI0,TIDDN, &
                       TINUM,TIMAS,TIFRC,ILGA,LEVA)
          DO IS=1,ISAINT
            TIWETRC(:,:,IS)=PIDRYRC(IS)
          ENDDO
          CALL RADPARI(TINUM,TIMAS,TIN0,TIPHI0,TIPSI,PIPHIS0,PIDPHI0, &
                       TIWETRC,TIDDN,REBCI,VEBCI,BCLDI, &
                       TIFRC,FR1BCI,FR2BCI,ILGA,LEVA)
        ENDIF
      ENDIF
!
!-----------------------------------------------------------------------
!       * PM2.5 AND PM10
!
      IF ( KXTRA1 ) THEN
        IF ( ISAINT > 0 .OR. ISAEXT > 0 ) THEN
          RHAT=0.5
          CALL SDAPROP (PEWETRC,PIWETRC,PEN0,PEPHI0,PEPSI,PEDDN, &
                        PIN0,PIPHI0,PIPSI,PIFRC,PIDDN,TA,RHAT, &
                        ILGA,LEVA)
        ENDIF
        ISPM=2
        ALLOCATE(RADC(ISPM))
        RADC(1)=0.5*2.5E-06
        RADC(2)=0.5*10.E-06
        PM2P5=0.
        PM10=0.
        PM2P5D=0.
        PM10D=0.
        IF ( ISAINT > 0 ) THEN
          ALLOCATE(FMASS(ILGA,LEVA,KINT,ISPM))
          ALLOCATE(FMASSD(ILGA,LEVA,KINT,ISPM))
          CALL INTSDPM(FMASS,FMASSD,PINUM,PIMAS,PIN0,PIPHI0,PIPSI, &
                       PIPHIS0,PIDPHI0,PIFRC,PIDDN,PIWETRC,PIDRYRC,RADC, &
                       RHOA,ISPM,ILGA,LEVA,ISAINT,KINT)
          PM2P5(:,:,1:KINT)=PM2P5(:,:,1:KINT)+FMASS(:,:,1:KINT,1)
          PM10(:,:,1:KINT)=PM10(:,:,1:KINT)+FMASS(:,:,1:KINT,2)
          PM2P5D(:,:,1:KINT)=PM2P5D(:,:,1:KINT)+FMASSD(:,:,1:KINT,1)
          PM10D(:,:,1:KINT)=PM10D(:,:,1:KINT)+FMASSD(:,:,1:KINT,2)
          DEALLOCATE(FMASS)
          DEALLOCATE(FMASSD)
        ENDIF
        IF ( ISAEXT > 0 ) THEN
          ALLOCATE(FMASS(ILGA,LEVA,KEXT,ISPM))
          ALLOCATE(FMASSD(ILGA,LEVA,KEXT,ISPM))
          CALL INTSDPM(FMASS,FMASSD,PENUM,PEMAS,PEN0,PEPHI0,PEPSI, &
                       PEPHIS0,PEDPHI0,PEFRC,PEDDN,PEWETRC,PEDRYRC,RADC, &
                       RHOA,ISPM,ILGA,LEVA,ISAEXT,KEXT)
          PM2P5(:,:,KINT+1:KINT+KEXT)= &
                       PM2P5(:,:,KINT+1:KINT+KEXT)+FMASS(:,:,1:KEXT,1)
          PM10(:,:,KINT+1:KINT+KEXT)= &
                       PM10(:,:,KINT+1:KINT+KEXT)+FMASS(:,:,1:KEXT,2)
          PM2P5D(:,:,KINT+1:KINT+KEXT)= &
                       PM2P5D(:,:,KINT+1:KINT+KEXT)+FMASSD(:,:,1:KEXT,1)
          PM10D(:,:,KINT+1:KINT+KEXT)= &
                       PM10D(:,:,KINT+1:KINT+KEXT)+FMASSD(:,:,1:KEXT,2)
          DEALLOCATE(FMASS)
          DEALLOCATE(FMASSD)
        ENDIF
        DEALLOCATE(RADC)
      ENDIF
!
!-----------------------------------------------------------------------
!       * DIAGNOSE AND FILTER SIZE DISTRIBUTION.
!
      VITRM=DPA/GRAV
      IF ( KXTRA2 ) THEN
        IF ( ISAINT > 0 .OR. ISAEXT > 0 .AND. ISDNUM > 1 ) THEN

          CALL SDAPROP (PEWETRC,PIWETRC,PEN0,PEPHI0,PEPSI,PEDDN, &
                          PIN0,PIPHI0,PIPSI,PIFRC,PIDDN,TA,RHA, &
                          ILGA,LEVA)
!
!         * ARRAYS FOR TOTAL AEROSOL NUMBER SIZE DISTRIBUTION AND
!         * AEROSOL MASS FOR EACH SEPARATE AEROSOL SPECIES. AEROSOL
!         * WATER IS ALSO PROVIDED. THE FOLLOWING INDICES ARE USED
!         * FOR AEROSOL MASS:
!         * 1 - 1ST EXTERNALLY MIXED SPECIES
!         * 2 - 2ND EXTERNALLY MIXED SPECIES
!         * ...
!         * KEXT - LAST EXTERNALLY MIXED SPECIES
!         * KEXT+1 - AEROSOL WATER FOR EXTERNALLY MIXED AEROSOL
!         * KEXT+2 - 1ST INTERNALLY MIXED SPECIES
!         * ...
!         * KEXT+KINT+1 - LAST INTERNALLY MIXED SPECIES
!         * KEXT+KINT+2 - AEROSOL WATER FOR INTERNALLY MIXED AEROSOL
!
          ALLOCATE (FNUMO(ILGA,LEVA,ISDNUM,KEXT+1))
          ALLOCATE (FMASO(ILGA,LEVA,ISDNUM,KEXT+KINT+2))
!
          CALL SDFILT(FNUMO,FMASO,PEN0,PEPHI0,PEPSI,PEDDN,PEDPHI0, &
                      PEPHIS0,PEWETRC,PENUM,PEMAS,PIN0,PIPHI0,PIPSI, &
                      PIDDN,PIDPHI0,PIPHIS0,PIFRC,PIWETRC,PINUM, &
                      PIMAS,ILGA,LEVA)
!
!         * CONVERT UNITS SO THAT CONCENTRATIONS WILL BE PROVIDED
!         * INSTEAD OF MASS MIXING RATIOS.
!
          DO KX=1,KEXT+1
          DO IS=1,ISDNUM
            FNUMO(:,:,IS,KX)=FNUMO(:,:,IS,KX)*RHOA(:,:)
          ENDDO
          ENDDO
          DO KX=1,KEXT+KINT+2
          DO IS=1,ISDNUM
            FMASO(:,:,IS,KX)=FMASO(:,:,IS,KX)*RHOA(:,:)
          ENDDO
          ENDDO
!
!         * AEROSOL NUMBER FOR EXTERNALLY MIXED TYPES OF AEROSOL.
!
          IF ( KEXT > 0 ) THEN
            TNSS=0.
            TNMD=0.
            DO KX=1,KEXT
              CNAME=AEXTF%TP(KX)%NAME
              IF ( CNAME(1:7) == 'SEASALT'   ) THEN
                DO ISD=1,ISDNUM
                  SSSN(:,:,ISD)=FNUMO(:,:,ISD,KX)
                  SNSS(:,ISD)=FNUMO(:,LEVA,ISD,KX)
                  TNSS(:)=TNSS(:)+FNUMO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'MINDUST'   ) THEN
                DO ISD=1,ISDNUM
                  SMDN(:,:,ISD)=FNUMO(:,:,ISD,KX)
                  SNMD(:,ISD)=FNUMO(:,LEVA,ISD,KX)
                  TNMD(:)=TNMD(:)+FNUMO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
            ENDDO
          ENDIF
!
!         * AEROSOL NUMBER FOR INTERNALLY MIXED TYPES OF AEROSOL.
!
          IF ( KINT > 0 ) THEN
            TNIA=0.
            DO ISD=1,ISDNUM
              SIAN(:,:,ISD)=FNUMO(:,:,ISD,KEXT+1)
              SNIA(:,ISD)=FNUMO(:,LEVA,ISD,KEXT+1)
              TNIA(:)=TNIA(:)+FNUMO(:,LEVA,ISD,KEXT+1)
            ENDDO
          ENDIF
!
!         * AEROSOL MASS FOR EXTERNALLY MIXED TYPES OF AEROSOL.
!
          SSSM=0.
          SMSS=0.
          TMSS=0.
          SMDM=0.
          SMMD=0.
          TMMD=0.
          SSUM=0.
          SMSP=0.
          TMSP=0.
          SOCM=0.
          SMOC=0.
          TMOC=0.
          SBCM=0.
          SMBC=0.
          TMBC=0.
          IF ( KEXT > 0 ) THEN
            DO KX=1,KEXT
              CNAME=AEXTF%TP(KX)%NAME
              IF ( CNAME(1:7) == 'SEASALT'   ) THEN
                DO ISD=1,ISDNUM
                  SSSM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMSS(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMSS(:)=TMSS(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'MINDUST'   ) THEN
                DO ISD=1,ISDNUM
                  SMDM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMMD(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMMD(:)=TMMD(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == '(NH4)2SO4' ) THEN
                DO ISD=1,ISDNUM
                  SSUM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMSP(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMSP(:)=TMSP(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'ORGCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SOCM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMOC(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMOC(:)=TMOC(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'BLCCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SBCM(:,:,ISD)=FMASO(:,:,ISD,KX)
                  SMBC(:,ISD)=FMASO(:,LEVA,ISD,KX)
                  TMBC(:)=TMBC(:)+FMASO(:,LEVA,ISD,KX)
                ENDDO
              ENDIF
            ENDDO
          ENDIF
!
!         * AEROSOL MASS FOR INTERNALLY MIXED TYPES OF AEROSOL.
!
          IF ( KINT > 0 ) THEN
            DO KX=1,KINT
              IKF=KEXT+KX+1
              CNAME=AINTF%TP(KX)%NAME
              IF ( CNAME(1:9) == 'SEASALT'   ) THEN
                DO ISD=1,ISDNUM
                  SSSM(:,:,ISD)=SSSM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMSS(:,ISD)=SMSS(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMSS(:)=TMSS(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:9) == 'MINDUST'   ) THEN
                DO ISD=1,ISDNUM
                  SMDM(:,:,ISD)=SMDM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMMD(:,ISD)=SMMD(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMMD(:)=TMMD(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:9) == '(NH4)2SO4'   ) THEN
                DO ISD=1,ISDNUM
                  SSUM(:,:,ISD)=SSUM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMSP(:,ISD)=SMSP(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMSP(:)=TMSP(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'ORGCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SOCM(:,:,ISD)=SOCM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMOC(:,ISD)=SMOC(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMOC(:)=TMOC(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
              IF ( CNAME(1:7) == 'BLCCARB'   ) THEN
                DO ISD=1,ISDNUM
                  SBCM(:,:,ISD)=SBCM(:,:,ISD)+FMASO(:,:,ISD,IKF)
                  SMBC(:,ISD)=SMBC(:,ISD)+FMASO(:,LEVA,ISD,IKF)
                  TMBC(:)=TMBC(:)+FMASO(:,LEVA,ISD,IKF)
                ENDDO
              ENDIF
            ENDDO
          ENDIF
!
!         * AEROSOL WATER CONTENT.
!
          IF ( KEXT > 0 ) THEN
            DO ISD=1,ISDNUM
              SEWM(:,:,ISD)=FMASO(:,:,ISD,KEXT+1)
              SEWH(:,ISD)=FMASO(:,LEVA,ISD,KEXT+1)
            ENDDO
          ENDIF
          IF ( KINT > 0 ) THEN
            IKF=KEXT+KINT+2
            DO ISD=1,ISDNUM
              SIWM(:,:,ISD)=FMASO(:,:,ISD,IKF)
              SIWH(:,ISD)=FMASO(:,LEVA,ISD,IKF)
            ENDDO
          ENDIF
!
          DO ISD=1,ISDNUM
!
!           * AEROSOL NUMBER AND DRY MASS FOR ALL TYPES OF AEROSOL.
!
            SDNU(:,:,ISD)=SUM(FNUMO(:,:,ISD,1:KEXT),DIM=3) &
                         +FNUMO(:,:,ISD,KEXT+1)
            SDMA(:,:,ISD)=SUM(FMASO(:,:,ISD,1:KEXT),DIM=3) &
                         +SUM(FMASO(:,:,ISD,KEXT+2:KEXT+KINT+1),DIM=3)
!
!           * TOTAL DRY AEROSOL MASS FOR EXTERNALLY MIXED TYPES.
!
            DO KX=1,KEXT
              SDCO(:,:,ISD)=FMASO(:,:,ISD,KX)
            ENDDO
!
!           * TOTAL DRY AEROSOL MASS FOR INTERNALLY MIXED TYPES.
!
            DO KXX=1,KINT
              KX=KXX+KEXT+1
              SDAC(:,:,ISD)=FMASO(:,:,ISD,KX)
            ENDDO
          ENDDO
!
          DEALLOCATE (FNUMO)
          DEALLOCATE (FMASO)
!
!         * VERTICALLY INTEGRATED VOLUME SIZE DISTRIBUTION. 
!         * AERONET SIZE BINS ARE USED.
!
          RADS=0.05E-06
          RADE=15.E-06
          DRX=0.5*(LOG10(RADE)-LOG(RADS))/(REAL(ISDIAG)-1.)
          RADS=10.**(LOG10(RADS)-DRX)
          RADE=10.**(LOG10(RADE)+DRX)
!
          ALLOCATE (VVOL(ILGA,ISDIAG))
!
          CALL VINTSD (VVOL,PEN0,PEPHI0,PEPSI,PEDPHI0,PEPHIS0, &
                       PEWETRC,PENUM,PEMAS,PIN0,PIPHI0,PIPSI, &
                       PIDPHI0,PIPHIS0,PIWETRC,PINUM,PIMAS,VITRM, &
                       RADS,RADE,ISDIAG,ILGA,LEVA)
!
!         * SAVE VOLUME SIZE DISTRIBUTION FOR DAYTIME, 
!         * CLEAR CONDITIONS.
!
          SDVL=0.
          DO IL=1,ILGA
            IF ( RMUA(IL) > 0.001 .AND. CLDA(IL) < 0.5 ) THEN
              SDVL(IL,:)=VVOL(IL,:)
            ENDIF
          ENDDO
!
          DEALLOCATE (VVOL)
!
        ENDIF
      ENDIF
!
!-----------------------------------------------------------------------
!     * DEALLOCATION OF PLA ARRAYS.
!
      DEALLOCATE(VITRM)
      DEALLOCATE(DIRSMN)
      DEALLOCATE(DIRSN)
      DEALLOCATE(DIRSMS)
      DEALLOCATE(RHOA)
      DEALLOCATE(RHAT)
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PEPHIS0)
        DEALLOCATE(PEDPHI0)
        DEALLOCATE(PEDDN  )
        DEALLOCATE(PEN0   )
        DEALLOCATE(PEPHI0 )
        DEALLOCATE(PEPSI  )
        DEALLOCATE(PEWETRC)
        DEALLOCATE(PENUM  )
        DEALLOCATE(PEMAS  )
        DEALLOCATE(PEFRC  )
        DEALLOCATE(PERE   )
        DEALLOCATE(PEVE   )
        DEALLOCATE(PELOAD )
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIPHIS0)
        DEALLOCATE(PIDPHI0)
        DEALLOCATE(PIDDN  )
        DEALLOCATE(PIN0   )
        DEALLOCATE(PIPHI0 )
        DEALLOCATE(PIPSI  )
        DEALLOCATE(PIWETRC)
        DEALLOCATE(PINUM  )
        DEALLOCATE(PIMAS  )
        DEALLOCATE(PIFRC  )
        DEALLOCATE(PIRE   )
        DEALLOCATE(PIVE   )
        DEALLOCATE(PILOAD )
        DEALLOCATE(PIDM   )
        DEALLOCATE(PIDN   )
        DEALLOCATE(PIDF   )
        DEALLOCATE(TIDDN  )
        DEALLOCATE(TIN0   )
        DEALLOCATE(TIPHI0 )
        DEALLOCATE(TIPSI  )
        DEALLOCATE(TIWETRC)
        DEALLOCATE(TINUM  )
        DEALLOCATE(TIMAS  )
        DEALLOCATE(TIFRC  )
      ENDIF
!
      END SUBROUTINE PAMD
