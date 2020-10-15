!> \file
!> \brief Output dust PLA parameters
!!
!! @author Knut von Salzen
!
!-----------------------------------------------------------------
      SUBROUTINE DPLAOUT (DEN0,DEPHI0,DEPSI,DEDDN, &
                          ISDIAG,ILGA,DESIZE,DEFLUX,DEFNUM)
!
      USE SDPARM, ONLY : AEXTF,INA,ISEXTMD,KEXTMD,R0,YCNST,YNA,YTINY
      USE FPDEF,  ONLY : R8
!
      IMPLICIT NONE
!
      REAL(R8), PARAMETER :: Y2CM3=1.E-06_R8 
      REAL(R8), PARAMETER :: Y2UG=1.E+15_R8
      INTEGER, INTENT(IN) :: ISDIAG !< Number of diagnostic sections 
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      REAL, INTENT(IN), DIMENSION(ILGA,1,ISEXTMD) :: DEN0  !< First PLA parameter \f$(n_{0,i})\f$ for mineral dust 
      REAL, INTENT(IN), DIMENSION(ILGA,1,ISEXTMD) :: DEPHI0 !< Second PLA parameter \f$(\phi_{0,i})\f$ for mineral dust 
      REAL, INTENT(IN), DIMENSION(ILGA,1,ISEXTMD) :: DEPSI !< Third PLA parameter \f$(\psi_{i})\f$ for mineral dust 
      REAL, INTENT(IN), DIMENSION(ILGA,1,ISEXTMD) :: DEDDN !< (Dry) density for mineral dust \f$[kg/m^3]\f$ 
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: DESIZE !< Mineral dust emissions size
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: DEFLUX !< Mineral dust emissions flux \f$[kg/m^2/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: DEFNUM !< Mineral dust emissions number
!
!     * INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ISDIAG) :: ANSD 
      REAL, DIMENSION(ISDIAG) :: AMSD
      REAL, DIMENSION(ISDIAG) :: APHIP
      REAL(R8) :: ATMP
      INTEGER :: IL,IS,IP,ISEC,ISP,ISI
      REAL :: RADB,RADE,PH0,PH1,DPH,PH,RAD
!
      ISEC=ISEXTMD
      RADB=AEXTF%TP(KEXTMD)%RADB
      RADE=AEXTF%TP(KEXTMD)%RADE
      PH0=LOG(RADB/R0)
      PH1=LOG(RADE/R0)
      DPH=PH1-PH0
      DO IL=1,ILGA
      DO IS=1,ISEXTMD
        DO IP=1,ISDIAG
          PH=PH0+REAL(IP-1)*DPH/REAL(ISDIAG-1)
          RAD=EXP(PH)
          APHIP(IP)=PH
          ISP=INA
          IF ( APHIP(IP) <= AEXTF%TP(KEXTMD)%PHI(1)%VL ) THEN
            ISP=1
          ELSE IF ( APHIP(IP) > AEXTF%TP(KEXTMD)%PHI(ISEC)%VR ) THEN
            ISP=ISEC
          ELSE
            DO ISI=1,ISEC
              IF (      APHIP(IP) >  AEXTF%TP(KEXTMD)%PHI(ISI)%VL &
                  .AND. APHIP(IP) <= AEXTF%TP(KEXTMD)%PHI(ISI)%VR) THEN
                ISP=ISI
              END IF
            ENDDO
          ENDIF
          IF ( ISP /= INA ) THEN
            IF ( DEN0(IL,1,ISP) > YTINY &
                          .AND. ABS(DEPSI(IL,1,ISP)-YNA) > YTINY ) THEN
              ATMP=-DEPSI(IL,1,ISP)*(APHIP(IP)-DEPHI0(IL,1,ISP))**2
              ATMP=                                                    &!PROC-DEPEND
                   EXP(ATMP)
              ANSD(IP)=DEN0(IL,1,ISP)*Y2CM3*ATMP
              AMSD(IP)=Y2UG*YCNST*((R0*RAD)**3)*DEDDN(IL,1,ISP)*ANSD(IP)
            ELSE
              ANSD(IP)=0.
              AMSD(IP)=0.
            ENDIF
          ELSE
            ANSD(IP)=0.
            AMSD(IP)=0.
          ENDIF
        ENDDO
!
        DO IP=1,ISDIAG
!        radius [um]
          DESIZE(IL,IP)=EXP(APHIP(IP))
!        dM/dlogR [ug/m3]
          DEFLUX(IL,IP)=AMSD(IP)
!        dN/dlogR [1/cm3]
          DEFNUM(IL,IP)=ANSD(IP)
        ENDDO
!
      ENDDO
      ENDDO
!
      END SUBROUTINE DPLAOUT
