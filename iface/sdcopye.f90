!>    \file 
!>
!>    \brief Copy size distribution information from input into corresponding PLA arrays.
!>
!>    \author
!>    K. von Salzen 
!
!-----------------------------------------------------------------------
!
      SUBROUTINE SDCOPYE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI, &
                         INDH,INDV,NSAMPL,NS0,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * APR 11/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDI
      USE SDPARM
!
      IMPLICIT NONE
!
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PENUM !< Aerosol number concentration for externally mixed aerosol \f$[1/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed aerosol \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEN0 !< 1st PLA size distribution parameter (\f$n_{0,i}\f$,amplitude) ext. mixture
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPHI0 !< 3rd pla size distribution parameter (\f$\phi_{0,i}\f$,width), ext. mixture 
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISAEXT) :: PEPSI !< 2nd pla size distribution parameter (\f$\psi_{i}\f$, mode size) ext. mixture
      INTEGER, INTENT(IN), DIMENSION(NS0:NSAMPL) :: INDH      !< 
      INTEGER, INTENT(IN), DIMENSION(NS0:NSAMPL) :: INDV      !<
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: ISI, NSAMPL, IL, IS, L, NX, KX, NS0
!
!-----------------------------------------------------------------------
!>    Copy results for externally mixed aerosol into corresponding
!>    PLA arrays.
!
      IF ( ISAEXT > 0 ) THEN
        PEN0  =YNA
        PEPHI0=YNA
        PEPSI =YNA
        PENUM =YNA
        PEMAS =YNA
      ENDIF
      DO NX=NS0,NSAMPL
        IL=INDH(NX)
        L =INDV(NX)
        IF ( L /= INA ) THEN
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PEN0  (IL,L,ISI)=CEXT(NX)%TP(KX)%PN0  (IS)
                PEPHI0(IL,L,ISI)=CEXT(NX)%TP(KX)%PPHI0(IS)
                PEPSI (IL,L,ISI)=CEXT(NX)%TP(KX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PENUM(IL,L,ISI)=CEXT(NX)%TP(KX)%NUM(IS)
                PEMAS(IL,L,ISI)=CEXT(NX)%TP(KX)%MAS(IS)
              ENDDO
            ENDIF
          ENDIF
        ELSE
          IF ( SDIMOD == 1 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PEN0  (IL,:,ISI)=CEXT(NX)%TP(KX)%PN0  (IS)
                PEPHI0(IL,:,ISI)=CEXT(NX)%TP(KX)%PPHI0(IS)
                PEPSI (IL,:,ISI)=CEXT(NX)%TP(KX)%PPSI (IS)
              ENDDO
            ENDIF
          ELSE IF ( SDIMOD == 2 ) THEN
            IF ( ISAEXT > 0 ) THEN
              DO ISI=1,ISAEXT
                KX=SEXTF%ISAER(ISI)%ITYP
                IS=SEXTF%ISAER(ISI)%ISI
                PENUM(IL,:,ISI)=CEXT(NX)%TP(KX)%NUM(IS)
                PEMAS(IL,:,ISI)=CEXT(NX)%TP(KX)%MAS(IS)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
      END SUBROUTINE SDCOPYE
