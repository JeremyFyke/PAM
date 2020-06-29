!>\file 
!>\brief Integration of aerosol size distribution for diagnostic purposes.
!>       A filter is available for removing unresolved/unrealistic features
!>       of the size distribution. 
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE INTSD(FVOLO,FPHIS0,FDPHI0,PNUM,PMAS,PN0,PHI0, &
                       PSI,PHIS0,DPHI0,WETRC,DRYRC, &
                       ISDIAG,NFILT,ILGA,LEVA,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDCODE
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers 
      INTEGER, INTENT(IN) :: ISDIAG !< Number of diagnostic sections
      INTEGER, INTENT(IN) :: NFILT !< Filter for removing unresolved/unrealistic features of the size distribution
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHI0 !< Section width
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PNUM !< Aerosol number concentration \f$[1/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PMAS !< Aerosol (dry) mass concentration \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< First PLA size distribution parameter (\f$n_{0,i}\f$, amplitude)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI !< Second PLA size distribution parameter (\f$\psi_{i}\f$, mode size) 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0 !< Third PLA size distribution parameter (\f$\phi_{0,i}\f$, width)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRC !< Radius for total (wet), externally mixed aerosol particles \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ISEC)              :: DRYRC !< Dry particle radius in the centres of the size sections \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISDIAG)  :: FPHIS0 !< Filtered particle sizes corresponding to section boundaries.
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISDIAG)  :: FDPHI0 !< Filtered width of diagnostic sections.
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDIAG) :: FVOLO !< Filtered volume size distribution 
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA,ISDIAG) :: FMOM3 
      INTEGER :: IS, ISC, ISD, IST, ISX, IL, L 
      REAL :: ALFGR, FGR, FPH1, FPH2, FPHIS1, FRAC, FPHIE1, FDPHI1, PHI0T, RMOM3
!
!-----------------------------------------------------------------------
!     * INTEGRATE PLA SIZE DISTRIBUTION OVER GIVEN SUB-SECTIONS.
!
      RMOM3=3.
      FMOM3=0.
      IF ( ISEC > 0 ) THEN
        DO IS=1,ISEC
        DO ISD=1,ISDIAG
        DO L=1,LEVA
        DO IL=1,ILGA
          FPH1=PHIS0(IL,L,IS)
          FPH2=PHIS0(IL,L,IS)+DPHI0(IL,L,IS)
          IF ( PNUM(IL,L,IS) > YTINY .AND. PMAS(IL,L,IS) > YTINY &
                             .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
            FGR=WETRC(IL,L,IS)/DRYRC(IS)
            ALFGR=LOG(FGR)
            FPH1=FPH1+ALFGR
            FPH2=FPH2+ALFGR
          ELSE
            ALFGR=0.
          ENDIF
          IF (    ( FPHIS0(IL,L,ISD) >= FPH1 &
              .AND. FPHIS0(IL,L,ISD) <= FPH2 ) &
            .OR. ( (FPHIS0(IL,L,ISD)+FDPHI0(IL,L,ISD)) >= FPH1 &
             .AND. (FPHIS0(IL,L,ISD)+FDPHI0(IL,L,ISD)) <= FPH2 ) ) THEN
!
!           * FOR FIRST PART OF THE SECTION.
!
            FPHIS1=MAX(FPHIS0(IL,L,ISD),FPH1)
            FPHIE1=MIN(FPHIS0(IL,L,ISD)+FDPHI0(IL,L,ISD),FPH2)
            FDPHI1=MAX(FPHIE1-FPHIS1,0.)
            PHI0T=PHI0(IL,L,IS)+ALFGR
            IF ( ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
              FMOM3(IL,L,ISD)=FMOM3(IL,L,ISD)+YCNST*PN0(IL,L,IS) &
                      *SDINTB(PHI0T,PSI(IL,L,IS),RMOM3,FPHIS1,FDPHI1)
            ENDIF
          ENDIF
        ENDDO
        ENDDO
        ENDDO
        ENDDO
      ENDIF
!
!-----------------------------------------------------------------------
!     * FILTER THE VOLUME SIZE DISTRIBUTION. THE NUMBER OF SUB-SECTIONS
!     * OVER THE WHICH THE FILTER IS APPLIED IS 2*NFILT+1.
!
      FRAC=1./REAL(2*NFILT+1)
      FVOLO=FMOM3
      DO ISX=1,ISDIAG
        DO ISC=1,NFILT
          IST=ISX+ISC
          IF ( IST <= ISDIAG ) THEN
            FVOLO(:,:,ISX)=FVOLO(:,:,ISX)+FMOM3(:,:,IST)
          ENDIF
        ENDDO
        DO ISC=1,NFILT
          IST=ISX-ISC
          IF ( IST >= 1 ) THEN
            FVOLO(:,:,ISX)=FVOLO(:,:,ISX)+FMOM3(:,:,IST)
          ENDIF
        ENDDO
        FVOLO(:,:,ISX)=FVOLO(:,:,ISX)*FRAC
      ENDDO
!
      END SUBROUTINE INTSD
