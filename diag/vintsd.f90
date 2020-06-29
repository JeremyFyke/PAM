!>\file 
!>\brief Volume aerosol size distribution using bin scheme - for diagnostic purposes.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE VINTSD (VVOL,PEN0,PEPHI0,PEPSI,PEDPHI0,PEPHIS0, &
                         PEWETRC,PENUM,PEMAS,PIN0,PIPHI0,PIPSI, &
                         PIDPHI0,PIPHIS0,PIWETRC,PINUM,PIMAS,VITRM, &
                         RADS,RADE,ISDIAG,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE 
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISDIAG !< Number of diagnostic sections
      REAL, INTENT(IN) :: RADS !< Radius lower limit
      REAL, INTENT(IN) :: RADE !< Radius upper limit
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VITRM !< Pressure in \f$kg/m^2\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of 
                                                               !<the size sections for externally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDPHI0 !< Dry particle radius in the centres of the size
                                                               !< sections for externally mixed aerosol \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed aerosol \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEWETRC !< Total/wet paricle radius \f$[m]\f$, ext. mixture 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$, amplitude) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$, width), int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of 
                                                               !< the size sections for internally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIDPHI0 !< Dry particle radius in the centres of the size
                                                               !< sections for internally mixed aerosol \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                             !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed
                                                             !< aerosol \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIWETRC !< Total/wet paricle radius \f$[m\f$, int. mixture
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: VVOL !< Vertically integrated volume size distribution. 
!
!     INTERNAL WORK VARIABLES
!      
      REAL, DIMENSION(ILGA,LEVA,ISDIAG) :: FVOLO,FIVOL,FEVOL,FPHIS0, &
                                           FDPHI0
      INTEGER :: KX, IS, IL, L, NFILT, NSUB
      REAL :: FPHIS, FPHIE, FDPHI0S
!
!-----------------------------------------------------------------------
!     * WIDTH OF DIAGNOSTIC SECTIONS.
!
      FPHIS=LOG(RADS/R0)
      FPHIE=LOG(RADE/R0)
      FDPHI0S=(FPHIE-FPHIS)/REAL(ISDIAG)
      FDPHI0=FDPHI0S
!
!     * PARTICLE SIZES CORRESPONDING TO SECTION BOUNDARIES.
!
      FPHIS0(:,:,1)=FPHIS
      DO IS=2,ISDIAG
        FPHIS0(:,:,IS)=FPHIS0(:,:,1)+REAL(IS-1)*FDPHI0(:,:,IS-1)
      ENDDO
!
!-----------------------------------------------------------------------
!     * STRENGTH OF FILTER. NO FILTER, IF ZERO. THE PARTICLE SIZE
!     * RANGE OF THE FILTER IS ALWAYS SMALLER THAN THE SMALLEST
!     * SECTION WIDTH.
!
      IF ( ISAINT > 0 ) THEN
        NSUB=INT(AINTF%DPSTAR/FDPHI0S)
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        DO KX=1,KEXT
          NSUB=MIN(NSUB,INT(AEXTF%TP(KX)%DPSTAR/FDPHI0S))
        ENDDO
      ENDIF
!      NFILT=INT(0.5*(REAL(NSUB)-1.))
      NFILT=1
!
!-----------------------------------------------------------------------
!     * INTEGRATE CONCENTRATIONS OVER SUB-SECTIONS AND FILTER.
!
      FVOLO=0.
      IF ( ISAINT > 0 ) THEN
        CALL INTSD(FIVOL,FPHIS0,FDPHI0,PINUM,PIMAS,PIN0,PIPHI0, &
                   PIPSI,PIPHIS0,PIDPHI0,PIWETRC,PIDRYRC, &
                   ISDIAG,NFILT,ILGA,LEVA,ISAINT)
        FVOLO=FVOLO+FIVOL
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        CALL INTSD(FEVOL,FPHIS0,FDPHI0,PENUM,PEMAS,PEN0,PEPHI0, &
                   PEPSI,PEPHIS0,PEDPHI0,PEWETRC,PEDRYRC, &
                   ISDIAG,NFILT,ILGA,LEVA,ISAEXT)
        FVOLO=FVOLO+FEVOL
      ENDIF
!
!     * VERTICALLY INTEGRATED VOLUME SIZE DISTRIBUTION.
!
      DO IL=1,ILGA
        VVOL(IL,:)=0.
        DO L=1,LEVA
          VVOL(IL,:)=VVOL(IL,:)+FVOLO(IL,L,:)*VITRM(IL,L)
        ENDDO
      ENDDO
!
      END SUBROUTINE VINTSD
