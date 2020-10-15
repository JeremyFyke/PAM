!>    \file 
!>    \brief Aerosol mass concentrations
!!
!!    @author K. von Salzen 
!
!-----------------------------------------------------------------------
!
      SUBROUTINE AMDIAG(ACAS,ACOA,ACBC,ACSS,ACMD,PEMAS,PIMAS,PIFRC, &
                        RHOA,ILGA,LEVA)
!-----------------------------------------------------------------------
!
      USE SDPARM, ONLY : IEXBC,IEXMD,IEXOC,IEXSO4,IEXSS, &
                         IINBC,IINMD,IINOC,IINSO4,IINSS, & 
                         ISAEXT,ISAINT, &
                         ISEXTBC,ISEXTMD,ISEXTOC,ISEXTSO4,ISEXTSS, &
                         ISINTBC,ISINTMD,ISINTOC,ISINTSO4,ISINTSS, &
                         KEXTBC,KEXTMD,KEXTOC,KEXTSO4,KEXTSS, &
                         KINTBC,KINTMD,KINTOC,KINTSO4,KINTSS, KINT
!
      IMPLICIT NONE 
!
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: ACAS !< Ammonium sulphate mass concentration \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: ACOA !< Organic aerosol mass concentration \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: ACBC !< Black carbon mass concentration \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: ACSS !< Sea salt mass concentration \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: ACMD !< Mineral dust mass concentration \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS !< Aerosol (dry) mass concentration for externally mixed
                                                             !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS !< Aerosol (dry) mass concentration for internally mixed
                                                             !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type
                                                                  !< for internally mixed aerosol
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!
!     INTERNAL WORK VARIABLES
!
      INTEGER :: IS
!
!     Calculate ammonium sulphate mass concentration
!
      ACAS=0.
      IF ( KEXTSO4 > 0 ) THEN
        DO IS=1,ISEXTSO4
          ACAS=ACAS+PEMAS(:,:,IEXSO4(IS))
        ENDDO
      ENDIF
      IF ( KINTSO4 > 0 ) THEN
        DO IS=1,ISINTSO4
          ACAS=ACAS+PIMAS(:,:,IINSO4(IS))*PIFRC(:,:,IINSO4(IS),KINTSO4)
        ENDDO
      ENDIF
      ACAS=ACAS*RHOA
!
!     Calculate organic aerosol mass concentration
!
      ACOA=0.
      IF ( KEXTOC > 0 ) THEN
        DO IS=1,ISEXTOC
          ACOA=ACOA+PEMAS(:,:,IEXOC(IS))
        ENDDO
      ENDIF
      IF ( KINTOC > 0 ) THEN
        DO IS=1,ISINTOC
          ACOA=ACOA+PIMAS(:,:,IINOC(IS))*PIFRC(:,:,IINOC(IS),KINTOC)
        ENDDO
      ENDIF
      ACOA=ACOA*RHOA
!
!     Calculate black carbon mass concentration.
!
      ACBC=0.
      IF ( KEXTBC > 0 ) THEN
        DO IS=1,ISEXTBC
          ACBC=ACBC+PEMAS(:,:,IEXBC(IS))
        ENDDO
      ENDIF
      IF ( KINTBC > 0 ) THEN
        DO IS=1,ISINTBC
          ACBC=ACBC+PIMAS(:,:,IINBC(IS))*PIFRC(:,:,IINBC(IS),KINTBC)
        ENDDO
      ENDIF
      ACBC=ACBC*RHOA
!
!     Calculate sea salt mass concentration.
!
      ACSS=0.
      IF ( KEXTSS > 0 ) THEN
        DO IS=1,ISEXTSS
          ACSS=ACSS+PEMAS(:,:,IEXSS(IS))
        ENDDO
      ENDIF
      IF ( KINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          ACSS=ACSS+PIMAS(:,:,IINSS(IS))*PIFRC(:,:,IINSS(IS),KINTSS)
        ENDDO
      ENDIF
      ACSS=ACSS*RHOA
!
!     Calculate mineral dust mass concentration.
!
      ACMD=0.
      IF ( KEXTMD > 0 ) THEN
        DO IS=1,ISEXTMD
          ACMD=ACMD+PEMAS(:,:,IEXMD(IS))
        ENDDO
      ENDIF
      IF ( KINTMD > 0 ) THEN
        DO IS=1,ISINTMD
          ACMD=ACMD+PIMAS(:,:,IINMD(IS))*PIFRC(:,:,IINMD(IS),KINTMD)
        ENDDO
      ENDIF
      ACMD=ACMD*RHOA
!
      END SUBROUTINE AMDIAG
