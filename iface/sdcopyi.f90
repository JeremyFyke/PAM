!> \file
!>
!> \brief Copy size distribution information from input into corresponding
!>        PLA arrays.
!>
!> @author Knut von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE SDCOPYI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIFRC, &
                         INDH,INDV,NSAMPL,NS0,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * APR 11/2006 - K.VONSALZEN   NEW.
!-----------------------------------------------------------------------
!
      USE SDI
      USE SDPARM
!
      IMPLICIT NONE
!
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM !< Aerosol number concentration for internally mixed
                                                              !< aerosol \f$[1/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                              !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,
                                                             !< amplitude) int. mixture
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,
                                                               !< width), int. mixture
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT) :: PIPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$,
                                                              !< mode size) int. mixture
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type
                                                                   !< for internally mixed aerosol
      INTEGER, INTENT(IN), DIMENSION(NS0:NSAMPL) :: INDH 
      INTEGER, INTENT(IN), DIMENSION(NS0:NSAMPL) :: INDV
      INTEGER, INTENT(IN)  :: NS0 !< First index to be selected
      INTEGER, INTENT(IN)  :: NSAMPL !< Number of points in the file
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, ALLOCATABLE, DIMENSION(:) :: FRC !< Fraction
!
!      * INTERNAL WORK FIELDS.
!
      INTEGER :: NX, IL, L, IS, ISI, KX 
!
!-----------------------------------------------------------------------
!>    Initialize work and io arrays and allocate memory.
!
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(FRC(AINTF%ISEC))
        PIFRC=0.
      ENDIF
!
!-----------------------------------------------------------------------
!>    Copy results for externally mixed aerosol into corresponding
!>    PLA arrays.
!
      IF ( ISAINT > 0 ) THEN
        PIN0  =YNA
        PIPHI0=YNA
        PIPSI =YNA
        PINUM =YNA
        PIMAS =YNA
      ENDIF
      DO NX=NS0,NSAMPL
        IL=INDH(NX)
        L =INDV(NX)
        IF ( L /= INA ) THEN
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PIN0  (IL,L,ISI)=CINT(NX)%PN0  (IS)
                PIPHI0(IL,L,ISI)=CINT(NX)%PPHI0(IS)
                PIPSI (IL,L,ISI)=CINT(NX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PINUM(IL,L,ISI)=CINT(NX)%NUM(IS)
              ENDDO
              PIMAS(IL,L,:)=0.
              DO KX=1,KINT
              DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
                PIMAS(IL,L,IS)=PIMAS(IL,L,IS)+CINT(NX)%TP(KX)%MAS(IS)
              ENDDO
              ENDDO
            ENDIF
          ENDIF
        ELSE
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PIN0  (IL,:,ISI)=CINT(NX)%PN0  (IS)
                PIPHI0(IL,:,ISI)=CINT(NX)%PPHI0(IS)
                PIPSI (IL,:,ISI)=CINT(NX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAINT > 0 ) THEN
              DO ISI=1,ISAINT
                IS=SINTF%ISAER(ISI)%ISI
                PINUM(IL,:,ISI)=CINT(NX)%NUM(IS)
              ENDDO
              PIMAS(IL,:,:)=0.
              DO KX=1,KINT
              DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
                PIMAS(IL,:,IS)=PIMAS(IL,:,IS)+CINT(NX)%TP(KX)%MAS(IS)
              ENDDO
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
!-----------------------------------------------------------------------
!>    Mass fraction of each externally mixed aerosol type relative
!>    to the total mass of the externally mixed aerosol.
!
      DO NX=NS0,NSAMPL
        IL=INDH(NX)
        L =INDV(NX)
        IF ( L /= INA ) THEN
          IF ( SDIMOD == 1 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,L,IS,KX)=CINT(NX)%TP(KX)%CONC(IS)
            ENDDO
            ENDDO
          ELSE IF ( SDIMOD == 2 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,L,IS,KX)=CINT(NX)%TP(KX)%MAS(IS)
            ENDDO
            ENDDO
          ENDIF
          IF ( ISAINT > 0 ) THEN
            FRC=SUM(PIFRC(IL,L,:,:),DIM=2)
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              IF ( FRC(IS) > 0. ) THEN
                PIFRC(IL,L,IS,KX)=PIFRC(IL,L,IS,KX)/FRC(IS)
              ELSE
                PIFRC(IL,L,IS,KX)=0.
              ENDIF
            ENDDO
            ENDDO
          ENDIF
        ELSE
          IF ( SDIMOD == 1 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,:,IS,KX)=CINT(NX)%TP(KX)%CONC(IS)
            ENDDO
            ENDDO
          ELSE IF ( SDIMOD == 2 ) THEN
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              PIFRC(IL,:,IS,KX)=CINT(NX)%TP(KX)%MAS(IS)
            ENDDO
            ENDDO
          ENDIF
          IF ( ISAINT > 0 ) THEN
            FRC=SUM(PIFRC(IL,LEVA,:,:),DIM=2)
            DO KX=1,KINT
            DO IS=AINTF%TP(KX)%ISCB,AINTF%TP(KX)%ISCE
              IF ( FRC(IS) > 0. ) THEN
                PIFRC(IL,:,IS,KX)=PIFRC(IL,:,IS,KX)/FRC(IS)
              ELSE
                PIFRC(IL,:,IS,KX)=0.
              ENDIF
            ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDDO
!
!-----------------------------------------------------------------------
!     * DEALLOCATE WORK ARRAY.
!
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(FRC)
      ENDIF
!
      END SUBROUTINE SDCOPYI
