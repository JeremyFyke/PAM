!>    \file
!>    \brief Radiation parameters (load, effective radius, effective variance) 
!>           for externally mixed particles.
!!    
!!    @author K. von Salzen
!    
!-----------------------------------------------------------------------
      SUBROUTINE RADPARE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                         PEWETRC,PEDDN,PERE,PEVE,PELOAD, &
                         ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * NOV 21/2012 - K. VON SALZEN    REMOVE INTERNALLY MIXED AEROSOL
!     * JAN 17/2012 - K. VON SALZEN    BASED ON SSRAD
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed
                                                              !< aerosol \f$[1/kg]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed
                                                              !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEWETRC !< Total/wet paricle radius \f$[m]\f$, ext. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEDDN !< (Dry) density for externally mixed aerosol particles
                                                              !< \f$[kg/m^3]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
                                                             !< amplitude) ext. mixture 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
                                                              !< mode size) ext. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
                                                               !< width), ext. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of 
                                                                !< the size sections for externally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEDPHI0 !< Dry particle radius in the centres of the size
                                                                !< sections for externally mixed aerosol \f$[m]\f$
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA,KEXT) :: PERE !< Effective radius 
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA,KEXT) :: PEVE !< Effective variance
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA,KEXT) :: PELOAD !< Load 
      REAL,  DIMENSION(ILGA,LEVA,ISAEXT) :: PEWETRT !< Total/wet paricle radius \f$[m]\f$ 
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL,  DIMENSION(ILGA,LEVA) :: TRE !< Effective radius
      REAL,  DIMENSION(ILGA,LEVA) :: TVE !< Effective variance
      REAL,  DIMENSION(ILGA,LEVA) :: TLOAD !< Load
!
!     INTERNAL WORK VARIABLES 
!
      INTEGER :: IS, ISX
!
!-----------------------------------------------------------------------
!     * INITIALIZATIONS.
!
      IF ( KEXT > 0 ) THEN
        PELOAD=0.
        PERE=0.
        PEVE=0.
      ENDIF
!
!     Externally mixed sea salt aerosol.
!
      IF ( KEXTSS > 0 ) THEN
        CALL EFFRVE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                    PEWETRC,PEDDN,TRE,TVE,TLOAD,ILGA,LEVA,IEXSS, &
                    KEXTSS,ISEXTSS)
        PELOAD(:,:,KEXTSS)=TLOAD
        PERE(:,:,KEXTSS)=TRE
        PEVE(:,:,KEXTSS)=TVE
      ENDIF
!
!     Externally mixed mineral dust aerosol. Only consider
!     dry size distribution (for consistency with radiation).
!
      IF ( KEXTMD > 0 ) THEN
        DO IS=1,ISEXTMD
          ISX=IEXMD(IS)
          PEWETRT(:,:,ISX)=PEDRYRC(ISX)
        ENDDO
        CALL EFFRVE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                    PEWETRT,PEDDN,TRE,TVE,TLOAD,ILGA,LEVA,IEXMD, &
                    KEXTMD,ISEXTMD)
        PELOAD(:,:,KEXTMD)=TLOAD
        PERE(:,:,KEXTMD)=TRE
        PEVE(:,:,KEXTMD)=TVE
      ENDIF
!
!     Externally mixed black carbon aerosol.
!
      IF ( KEXTBC > 0 ) THEN
        DO IS=1,ISEXTBC
          ISX=IEXBC(IS)
          PEWETRT(:,:,ISX)=PEDRYRC(ISX)
        ENDDO
        CALL EFFRVE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                    PEWETRT,PEDDN,TRE,TVE,TLOAD,ILGA,LEVA,IEXBC, &
                    KEXTBC,ISEXTBC)
        PELOAD(:,:,KEXTBC)=TLOAD
        PERE(:,:,KEXTBC)=TRE
        PEVE(:,:,KEXTBC)=TVE
      ENDIF
!
!     Externally mixed organic carbon aerosol.
!
      IF ( KEXTOC > 0 ) THEN
        DO IS=1,ISEXTOC
          ISX=IEXOC(IS)
          PEWETRT(:,:,ISX)=PEDRYRC(ISX)
        ENDDO
        CALL EFFRVE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                    PEWETRT,PEDDN,TRE,TVE,TLOAD,ILGA,LEVA,IEXOC, &
                    KEXTOC,ISEXTOC)
        PELOAD(:,:,KEXTOC)=TLOAD
        PERE(:,:,KEXTOC)=TRE
        PEVE(:,:,KEXTOC)=TVE
      ENDIF
!
      END SUBROUTINE RADPARE
