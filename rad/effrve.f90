!>    \file
!>    \brief Radiation parameters for externally mixed types of aerosols.
!!    
!!    @author K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE EFFRVE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                        PEWETRC,PEDDN,TRE,TVE,TLOAD,ILGA,LEVA,IEXTP, &
                        KEXTTP,ISEXTTP)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * JAN 17/2012 - K. VON SALZEN    BASED ON EFFRV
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
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0  !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
                                                              !< amplitude) ext. mixture 
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
                                                              !< mode size) ext. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
                                                               !< width), ext. mixture
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of
                                                                !< the size sections for externally mixed aerosol
      REAL, INTENT(IN),  DIMENSION(ILGA,LEVA,ISAEXT) :: PEDPHI0 !< Dry particle radius in the centres of the size
                                                                !< sections for externally mixed aerosol \f$[m]\f$
      INTEGER, INTENT(IN), DIMENSION(ISEXTTP) :: IEXTP !< Aerosol tracer index
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: TRE !< Effective radius 
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: TVE !< Effective variance
      REAL, INTENT(OUT),  DIMENSION(ILGA,LEVA) :: TLOAD !< Load
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: KEXTTP !< Number of externally mixed aerosol types
      INTEGER, INTENT(IN) :: ISEXTTP !< Number of size sections for externally mixed aerosol
!
!     INTERNAL WORK VARIABLES 
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: &
                                      SENUM,SEMAS,SEWETRC,SEDDN, &
                                      SEN0,SEPSI,SEPHI0,SEPHIS0,SEDPHI0
      REAL, ALLOCATABLE, DIMENSION(:) :: SEDRYRC
      INTEGER :: IS
!
!-----------------------------------------------------------------------
!     * ALLOCATE MEMORY.
!
      IF ( KEXTTP > 0 ) THEN
        ALLOCATE (SENUM  (ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEMAS  (ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEN0   (ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEPSI  (ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEPHI0 (ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEPHIS0(ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEDPHI0(ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEWETRC(ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEDDN  (ILGA,LEVA,ISEXTTP))
        ALLOCATE (SEDRYRC(ISEXTTP))
      ENDIF
!
!     Type-specific aerosol size distribution parameters.
!
      IF ( KEXTTP > 0 ) THEN
        DO IS=1,ISEXTTP
          SENUM  (:,:,IS)=PENUM  (:,:,IEXTP(IS))
          SEMAS  (:,:,IS)=PEMAS  (:,:,IEXTP(IS))
          SEN0   (:,:,IS)=PEN0   (:,:,IEXTP(IS))
          SEPSI  (:,:,IS)=PEPSI  (:,:,IEXTP(IS))
          SEPHI0 (:,:,IS)=PEPHI0 (:,:,IEXTP(IS))
          SEPHIS0(:,:,IS)=PEPHIS0(:,:,IEXTP(IS))
          SEDPHI0(:,:,IS)=PEDPHI0(:,:,IEXTP(IS))
          SEWETRC(:,:,IS)=PEWETRC(:,:,IEXTP(IS))
          SEDDN  (:,:,IS)=PEDDN  (:,:,IEXTP(IS))
          SEDRYRC(IS) = PEDRYRC(IEXTP(IS))
        ENDDO
      ENDIF
!
!     Effective radius and variance for wet aerosol.
!
      IF ( KEXTTP > 0 ) THEN
        CALL EFFRV(SENUM,SEMAS,SEN0,SEPHI0,SEPSI,SEPHIS0,SEDPHI0, &
                   SEWETRC,SEDRYRC,SEDDN,TLOAD,TRE,TVE,ILGA,LEVA, &
                   ISEXTTP)
      ENDIF
!
!     * DEALLOCATE MEMORY.
!
      IF ( KEXTTP > 0 ) THEN
        DEALLOCATE (SENUM  )
        DEALLOCATE (SEMAS  )
        DEALLOCATE (SEN0   )
        DEALLOCATE (SEPSI  )
        DEALLOCATE (SEPHI0 )
        DEALLOCATE (SEPHIS0)
        DEALLOCATE (SEDPHI0)
        DEALLOCATE (SEWETRC)
        DEALLOCATE (SEDRYRC)
        DEALLOCATE (SEDDN  )
      ENDIF
!
      END SUBROUTINE EFFRVE
