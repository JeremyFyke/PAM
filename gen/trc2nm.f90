!>\file 
!>\brief Extract PLA aerosol number and mass concentrations from basic
!>       tracer arrays in the GCM. Calculate total mass and mass fractions 
!>       for internally mixed types of aerosol.   
!!
!! @author S. Hanna 
!     
!-----------------------------------------------------------------------
      SUBROUTINE TRC2NM (TRAC,PENUM,PEMAS,PINUM,PIMAS,PIFRC,ILGA,LEVA) 
!
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * DEC 02/2019 - S. HANNA  CONSOLIDATED CODE FROM SUBROUTINES PAM 
!                               AND PAMD
!-----------------------------------------------------------------------
!
      USE SDPARM
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                                !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed
                                                                !< aerosol \f$[1/kg]\f$
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed
                                                                !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed
                                                                !< aerosol \f$[1/kg]\f$ 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type
                                                                     !< for internally mixed aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,NTRACT) :: TRAC !< Tracer array
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: KX, IMLIN, IL, L, IS, IST
      REAL :: XRTMP
!      
!-----------------------------------------------------------------------
!
!     * EXTRACT PLA AEROSOL NUMBER AND MASS CONCENTRATIONS FROM BASIC
!     * TRACER ARRAYS IN THE GCM.
!
      IF ( ISAEXT > 0 ) THEN
        PENUM=TRAC(:,:,INSEX:INFEX)
        PEMAS=TRAC(:,:,IMSEX:IMFEX)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PINUM=TRAC(:,:,INSIN:INFIN)
      ENDIF
!
!-----------------------------------------------------------------------
!     * TOTAL MASS AND MASS FRACTIONS FOR INTERNALLY MIXED TYPES
!     * OF AEROSOL.
!
!
      IF ( ISAINT > 0 ) PIMAS=0.
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        PIMAS(:,:,IS)=PIMAS(:,:,IS)+TRAC(:,:,IMLIN)
      ENDDO
      ENDDO
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        KX=SINTF%ISAER(IS)%ITYP(IST)
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        DO L=1,LEVA
        DO IL=1,ILGA
          XRTMP=TRAC(IL,L,IMLIN)
          IF ( 2+ABS(EXPONENT(XRTMP) - EXPONENT(PIMAS(IL,L,IS))) &
              < MAXEXPONENT(XRTMP) .AND. PIMAS(IL,L,IS)/=0. ) THEN
            IF ( XRTMP > YTINY ) THEN
              PIFRC(IL,L,IS,KX)=MIN(MAX(XRTMP/PIMAS(IL,L,IS),0.),1.)
            ELSE
              PIFRC(IL,L,IS,KX)=0.
            ENDIF
          ELSE
            PIFRC(IL,L,IS,KX)=1./REAL(SINTF%ISAER(IS)%ITYPT)
          ENDIF
        ENDDO
        ENDDO
      ENDDO
      ENDDO
!
      END SUBROUTINE TRC2NM
