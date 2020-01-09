!>    \file 
!>    \brief Sea salt generation
!>
!>    @author K. von Salzen
!      
      SUBROUTINE SSGEN (PEDNDT,PEDMDT,PIDFDT,PIDNDT,PIDMDT,PEMAS, &
                        PENUM,PIMAS,PINUM,PEDPHI0,PEPHIS0,PIDPHI0, &
                        PIPHIS0,PIFRC,PIDDN,ZSPD,FOCN, &
                        SICN,DT,SICN_CRT,ILGA,LEVA)
!-----------------------------------------------------------------------
!     PURPOSE:
!     --------
!     SEA SALT GENERATION
!
!     HISTORY:
!     --------
!     * FEB 10/2015 - K.VONSALZEN   INTRODUCTION OF SUBGRID OCEAN FRACTION
!     * MAR 11/2009 - K.VONSALZEN   CALCULATE TENDENCIES INSTEAD OF
!     *                             DIRECT ADJUSTMENT
!     * JAN 12/2009 - K.VONSALZEN   REMOVE DENSITY CALCULATIONS AND
!     *                             RESTRICT CALCULATIONS FOR INTERNALLY
!     *                             MIXED AEROSOL TO SURFACE
!     * JUN 14/2007 - K.VONSALZEN   NEW
!
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE
!
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEDPHI0 !< Dry particle radius in the centres of the size sections for externally mixed aerosol \f$[m]\f$ 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHIS0 !< Dry particle size ln(Rp /R0 ) at the boundaries of the size sections for externally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIDPHI0 !< Section size parameter (DPST) for internally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIPHIS0 !< Dry particle size ln(Rp /R0 ) at the boundaries of the size sections for internally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed aerosol \f$[1/kg]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT) :: PIDDN !< (Dry) density for internally mixed aerosol particles \f$[kg/m^3]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed aerosol \f$[1/kg]\f$ 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type for internally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ZSPD !< Surface wind speed \f$[m/s]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA) :: FOCN !< Fraction of ocean
      REAL, INTENT(IN),  DIMENSION(ILGA) :: SICN !< Fraction of sea ice
      REAL, INTENT(IN) :: DT !< Model time step \f$[s]\f$ 
      REAL, INTENT(IN) :: SICN_CRT !< Critical sea ice fraction
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDNDT !< Number tendency, external mixture \f$[1/kg/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDMDT !< Mass tendency, external mixture \f$[kg/kg/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIDNDT !< Number tendency, internal mixture \f$[1/kg/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIDMDT !< Mass tendency, internal mixture \f$[kg/kg/sec]\f$ 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIDFDT !< Aerosol species mass fraction tendency internal mixture \f$[1/sec]\f$
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!      
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AEPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AEN0
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AEPSI
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AIPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AIN0
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AIPSI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEN0 
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEPSI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEDDN
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEDPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEPHIS0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BENUM 
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BEMAS
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIN0 
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIPSI
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIDDN
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIDPHI0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIPHIS0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BINUM
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: BIMAS
      REAL, ALLOCATABLE, DIMENSION(:,:) :: CIMAST
      REAL, ALLOCATABLE, DIMENSION(:,:) :: CINUMT
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: CIMAF
      REAL, ALLOCATABLE, DIMENSION(:) :: FWAT
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IL, IS
!
!-----------------------------------------------------------------------
!
!     * ALLOCATION OF ARRAYS AND INITIALIZATION.
!
      ALLOCATE (FWAT (ILGA))
      IF ( ISEXTSS > 0 ) THEN
        ALLOCATE (AEPHI0 (ILGA,ISEXTSS))
        ALLOCATE (AEN0   (ILGA,ISEXTSS))
        ALLOCATE (AEPSI  (ILGA,ISEXTSS))
        ALLOCATE (BEPHI0 (ILGA,1,ISEXTSS))
        ALLOCATE (BEN0   (ILGA,1,ISEXTSS))
        ALLOCATE (BEPSI  (ILGA,1,ISEXTSS))
        ALLOCATE (BEDDN  (ILGA,1,ISEXTSS))
        ALLOCATE (BEDPHI0(ILGA,1,ISEXTSS))
        ALLOCATE (BEPHIS0(ILGA,1,ISEXTSS))
        ALLOCATE (BENUM  (ILGA,1,ISEXTSS))
        ALLOCATE (BEMAS  (ILGA,1,ISEXTSS))
      ENDIF
      IF ( ISINTSS > 0 ) THEN
        ALLOCATE (AIPHI0 (ILGA,ISINTSS))
        ALLOCATE (AIN0   (ILGA,ISINTSS))
        ALLOCATE (AIPSI  (ILGA,ISINTSS))
        ALLOCATE (BIPHI0 (ILGA,1,ISINTSS))
        ALLOCATE (BIN0   (ILGA,1,ISINTSS))
        ALLOCATE (BIPSI  (ILGA,1,ISINTSS))
        ALLOCATE (BIDDN  (ILGA,1,ISINTSS))
        ALLOCATE (BIDPHI0(ILGA,1,ISINTSS))
        ALLOCATE (BIPHIS0(ILGA,1,ISINTSS))
        ALLOCATE (BINUM  (ILGA,1,ISINTSS))
        ALLOCATE (BIMAS  (ILGA,1,ISINTSS))
        ALLOCATE (CIMAST (ILGA,ISINTSS))
        ALLOCATE (CINUMT (ILGA,ISINTSS))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE (CIMAF  (ILGA,ISAINT,KINT))
      ENDIF
      IF ( KEXT > 0 ) THEN
        PEDNDT=0.
        PEDMDT=0.
      ENDIF
      IF ( KINT > 0 ) THEN
        PIDNDT=0.
        PIDMDT=0.
        PIDFDT=0.
      ENDIF
!
!     * SEA SALT EQUILIBRIUM SIZE DISTRIBUTIONS.
!
      !> Find sea salt equilibrium size distributions
!
      FWAT=0.
      DO IL=1,ILGA
        IF ( SICN(IL) .LT. SICN_CRT ) THEN
          FWAT(IL)=FOCN(IL)*(1.-SICN(IL))
        ENDIF
      ENDDO
      IF ( KEXTSS > 0 ) THEN
        CALL SSFCC(AEN0,AEPHI0,AEPSI,ZSPD,FWAT,ILGA,ISEXTSS)
      ENDIF
      IF ( KINTSS > 0 ) THEN
        CALL SSFCC(AIN0,AIPHI0,AIPSI,ZSPD,FWAT,ILGA,ISINTSS)
      ENDIF
!
!     * CONVERT RESULTS.
!
      !> Convert results
!
      IF ( KEXTSS > 0 ) THEN
        BEN0   (:,1,:)=AEN0 (:,:)
        BEPHI0 (:,1,:)=AEPHI0(:,:)
        BEPSI  (:,1,:)=AEPSI (:,:)
        DO IS=1,ISEXTSS
          BEDDN  (:,1,IS)=AEXTF%TP(KEXTSS)%DENS
          BEDPHI0(:,1,IS)=PEDPHI0(:,LEVA,IEXSS(IS))
          BEPHIS0(:,1,IS)=PEPHIS0(:,LEVA,IEXSS(IS))
        ENDDO
      ENDIF
      IF ( KINTSS > 0 ) THEN
        BIN0   (:,1,:)=AIN0 (:,:)
        BIPHI0 (:,1,:)=AIPHI0(:,:)
        BIPSI  (:,1,:)=AIPSI (:,:)
        DO IS=1,ISINTSS
          BIDDN  (:,1,IS)=AINTF%TP(KINTSS)%DENS
          BIDPHI0(:,1,IS)=PIDPHI0(:,LEVA,IINSS(IS))
          BIPHIS0(:,1,IS)=PIPHIS0(:,LEVA,IINSS(IS))
        ENDDO
      ENDIF
!
!     * MASS AND NUMBER CONCENTRATIONS.
!
      !> Get mass and number concentrations
!
      IF ( KEXTSS > 0 ) THEN
        CALL PLA2NM(BENUM,BEMAS,BEN0,BEPHI0,BEPSI,BEPHIS0,BEDPHI0, &
                    BEDDN,ILGA,1,ISEXTSS)
      ENDIF
      IF ( KINTSS > 0 ) THEN
        CALL PLA2NM(BINUM,BIMAS,BIN0,BIPHI0,BIPSI,BIPHIS0,BIDPHI0, &
                    BIDDN,ILGA,1,ISINTSS)
      ENDIF
!
!     * MASS AND NUMBER TENDENCIES FOR EXTERNALLY MIXED AEROSOL.
!
      !> Get mass and number tendencies for externally mixed aerosol.
!
      DO IS=1,ISEXTSS
      DO IL=1,ILGA
        IF (       ABS(BENUM(IL,1,IS)-YNA) > YTINY &
             .AND. ABS(BEMAS(IL,1,IS)-YNA) > YTINY ) THEN
          PEDNDT(IL,LEVA,IEXSS(IS))=FWAT(IL)*(BENUM(IL,1,IS) &
                                    -PENUM(IL,LEVA,IEXSS(IS)))/DT
          PEDMDT(IL,LEVA,IEXSS(IS))=FWAT(IL)*(BEMAS(IL,1,IS) &
                                    -PEMAS(IL,LEVA,IEXSS(IS)))/DT
        ENDIF
      ENDDO
      ENDDO
!
!     * TOTAL AEROSOL MASS AND NUMBER FOR INTERNALLY MIXED TYPES OF
!     * AEROSOL AFTER EXTRACTION OF SEA SALT FOR INITIAL AEROSOL
!     * SIZE DISTRIBUTIONS. THE IMPLICIT ASSUMPTION FOR THE CHANGE
!     * IN AEROSOL NUMBER IS THAT THE AEROSOL NUMBER FOR EACH SPECIES
!     * IS PROPORTIONAL TO THE VOLUME FRACTION OF THE SPECIES.
!
      !> Get total aerosol mass and number for internally mixed types of 
      !> aerosol after extraction of sea salt for initial aerosol
      !> size distributions.\n
      !> The implicit assumption for the change in aerosol number is 
      !> that the aerosol number for each species is proportional to 
      !> the volume fraction of the species.
!
      IF ( KINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          CIMAST(:,IS)=PIMAS(:,LEVA,IINSS(IS))
          CINUMT(:,IS)=PINUM(:,LEVA,IINSS(IS))
        ENDDO
        DO IS=1,ISINTSS
        DO IL=1,ILGA
          IF (          ABS(BINUM(IL,1,IS)-YNA) > YTINY &
                  .AND. ABS(BIMAS(IL,1,IS)-YNA) > YTINY ) THEN
            CIMAST(IL,IS)=CIMAST(IL,IS) &
              -PIFRC(IL,LEVA,IINSS(IS),KINTSS)*PIMAS(IL,LEVA,IINSS(IS))
            CINUMT(IL,IS)=CINUMT(IL,IS) &
             -PINUM(IL,LEVA,IINSS(IS))*(PIFRC(IL,LEVA,IINSS(IS),KINTSS) &
                       *PIDDN(IL,LEVA,IINSS(IS))/AINTF%TP(KINTSS)%DENS)
            CIMAST(IL,IS)=MAX(CIMAST(IL,IS),0.)
            CINUMT(IL,IS)=MAX(CINUMT(IL,IS),0.)
          ENDIF
        ENDDO
        ENDDO
      ENDIF
!
!     * TOTAL AEROSOL MASS AND NUMBER AFTER ADDITION OF EQUILIBRIUM
!     * SEA SALT AEROSOL CONCENTRATIONS.
!
      !> Get total aerosol mass and number after addition of equilibrium
      !> sea salt aerosol concentrations.
!
      IF ( KINTSS > 0 ) THEN
        DO IS=1,ISINTSS
        DO IL=1,ILGA
          IF (          ABS(BINUM(IL,1,IS)-YNA) > YTINY &
                  .AND. ABS(BIMAS(IL,1,IS)-YNA) > YTINY ) THEN
            CIMAST(IL,IS)=CIMAST(IL,IS)+BIMAS(IL,1,IS)
            CINUMT(IL,IS)=CINUMT(IL,IS)+BINUM(IL,1,IS)
          ENDIF
        ENDDO
        ENDDO
      ENDIF
!
!     * ADJUST TOTAL CONCENTRATIONS AFTER EMISSION OF SEA SALT TO
!     * ACCOUNT FOR LACK OF EMISSIONS FROM NON-OCEAN FRACTION OF GRID CELL.
!
      !> Adjust total concentrations after emission of sea salt to
      !> account for lack of emissions from non-ocean fraction of grid cell.
!
      IF ( KINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          CIMAST(:,IS)=(1.-FWAT(:))*PIMAS(:,LEVA,IINSS(IS)) + &
                       FWAT(:)*CIMAST(:,IS)
          CINUMT(:,IS)=(1.-FWAT(:))*PINUM(:,LEVA,IINSS(IS)) + &
                       FWAT(:)*CINUMT(:,IS)
        ENDDO
      ENDIF
!
!     * NEW SEA SALT MASS FRACTION FOR INTERNALLY MIXED TYPES OF
!     * AEROSOL.
!
      !> Get new sea salt mass fraction for internally mixed types of
      !> aerosol.
!
      IF ( KINT > 0 ) THEN
        CIMAF=PIFRC(:,LEVA,:,:)
      ENDIF
      IF ( KINTSS > 0 ) THEN
        DO IS=1,ISINTSS
        DO IL=1,ILGA
          IF (             CIMAST(IL,IS) > YTINY &
                  .AND. ABS(BINUM(IL,1,IS)-YNA) > YTINY &
                  .AND. ABS(BIMAS(IL,1,IS)-YNA) > YTINY ) THEN
            CIMAF(IL,IINSS(IS),:)=CIMAF(IL,IINSS(IS),:) &
                                *PIMAS(IL,LEVA,IINSS(IS))/CIMAST(IL,IS)
            CIMAF(IL,IINSS(IS),KINTSS)= &
                                (1.-FWAT(IL))*CIMAF(IL,IINSS(IS),KINTSS) &
                                  +FWAT(IL)*BIMAS(IL,1,IS)/CIMAST(IL,IS)
          ELSE
            CIMAF(IL,IINSS(IS),:)=PIFRC(IL,LEVA,IINSS(IS),:)
          ENDIF
        ENDDO
        ENDDO
      ENDIF
!
!     * MASS, NUMBER, AND MASS FRACTION TENDENCIES FOR INTERNALLY
!     * MIXED TYPES OF AEROSOL.
!
      !> Get mass, number, and mass fraction tendencies for internally
      !> mixed types of aerosol.
!
      IF ( KINT > 0 ) THEN
        PIDFDT(:,LEVA,:,:)=(CIMAF-PIFRC(:,LEVA,:,:))/DT
      ENDIF
      IF ( KINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          PIDNDT(:,LEVA,IINSS(IS))=(CINUMT(:,IS) &
                                   -PINUM(:,LEVA,IINSS(IS)))/DT
          PIDMDT(:,LEVA,IINSS(IS))=(CIMAST(:,IS) &
                                   -PIMAS(:,LEVA,IINSS(IS)))/DT
        ENDDO
      ENDIF
!
!     * DEALLOCATION OF WORK ARRAYS.
!
      DEALLOCATE (FWAT )
      IF ( ISEXTSS > 0 ) THEN
        DEALLOCATE (AEPHI0 )
        DEALLOCATE (AEN0   )
        DEALLOCATE (AEPSI  )
        DEALLOCATE (BEPHI0 )
        DEALLOCATE (BEN0   )
        DEALLOCATE (BEPSI  )
        DEALLOCATE (BEDDN  )
        DEALLOCATE (BEDPHI0)
        DEALLOCATE (BEPHIS0)
        DEALLOCATE (BENUM  )
        DEALLOCATE (BEMAS  )
      ENDIF
      IF ( ISINTSS > 0 ) THEN
        DEALLOCATE (AIPHI0 )
        DEALLOCATE (AIN0   )
        DEALLOCATE (AIPSI  )
        DEALLOCATE (BIPHI0 )
        DEALLOCATE (BIN0   )
        DEALLOCATE (BIPSI  )
        DEALLOCATE (BIDDN  )
        DEALLOCATE (BIDPHI0)
        DEALLOCATE (BIPHIS0)
        DEALLOCATE (BINUM  )
        DEALLOCATE (BIMAS  )
        DEALLOCATE (CIMAST )
        DEALLOCATE (CINUMT )
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE (CIMAF)
      ENDIF
!
      END SUBROUTINE SSGEN
