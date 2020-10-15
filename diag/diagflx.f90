!>\file
!>\brief Diagnosis of vertically integrated sources and sinks of aerosol
!>       (OC, BC, sulphate, mineral dust, and sea salt) based on 3D
!>       tendencies.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE DIAGFLX(VOA,VBC,VSU,VMD,VSS, &
                         PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC, &
                         VITRM,DT,ILGA,LEVA)
!
      USE SDPARM, ONLY : IEXBC,IEXMD,IEXOC,IEXSO4,IEXSS, &
                         IINBC,IINMD,IINOC,IINSO4,IINSS, &
                         ISAEXT,ISAINT, &
                         ISEXTBC,ISEXTMD,ISEXTOC,ISEXTSO4,ISEXTSS, &
                         ISINTBC,ISINTMD,ISINTOC,ISINTSO4,ISINTSS, &
                         KINT,KINTBC,KINTMD,KINTOC,KINTSO4,KINTSS
!
      IMPLICIT NONE 
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN) :: DT !< Model time step \f$[s]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA) :: VOA !< vertically integrated sources and sinks of OC aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA) :: VBC !< vertically integrated sources and sinks of BC aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA) :: VSU !< vertically integrated sources and sinks of sulfate aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA) :: VMD !< vertically integrated sources and sinks of mineral dust aerosol
      REAL, INTENT(OUT), DIMENSION(ILGA) :: VSS !< vertically integrated sources and sinks of sea salt aerosol
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VITRM !< Pressure in \f$kg/m^2\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDMDT !< Mass tendency \f$[kg/kg/sec]\f$, ext. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEMAS  !< Aerosol (dry) mass concentration for externally mixed 
                                                              !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIDMDT !< Mass tendency \f$[kg/kg/sec]\f$, int. mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIMAS  !< Aerosol (dry) mass concentration for internally mixed
                                                              !< aerosol \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIDFDT !< Aerosol species mass fraction tendency \f$[1/sec]\f$, int mixture
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIFRC !< Aerosol (dry) mass fraction for each aerosol type
      REAL, DIMENSION(ILGA) :: TMP
!
!     INTERNAL WORK VARIABLES
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PIMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRCT
      INTEGER :: IS, ISX, L 
!
!-----------------------------------------------------------------------
!     * ALLOCATE WORK SPACE.
!
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEMAST(ILGA,LEVA,ISAEXT))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIMAST(ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRCT(ILGA,LEVA,ISAINT,KINT))
      ENDIF
!
!     * UPDATE AEROSOL NUMBER AND MASS.
!
      IF ( ISAEXT > 0 ) THEN
        PEMAST=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PIMAST=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRCT=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
      VOA=0.
      VBC=0.
      VSU=0.
      VMD=0.
      VSS=0.
!
!     * DIAGNOSE COLUMN-INTEGRATED SOURCES AND SINKS FOR EXTERNALLY
!     * MIXED TYPES OF AEROSOL.
!
      IF ( ISEXTOC > 0 ) THEN
        DO IS=1,ISEXTOC
          ISX=IEXOC(IS)
          DO L=1,LEVA
            VOA(:)=VOA(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTBC > 0 ) THEN
        DO IS=1,ISEXTBC
          ISX=IEXBC(IS)
          DO L=1,LEVA
            VBC(:)=VBC(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTSO4 > 0 ) THEN
        DO IS=1,ISEXTSO4
          ISX=IEXSO4(IS)
          DO L=1,LEVA
            VSU(:)=VSU(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTMD > 0 ) THEN
        DO IS=1,ISEXTMD
          ISX=IEXMD(IS)
          DO L=1,LEVA
            VMD(:)=VMD(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTSS > 0 ) THEN
        DO IS=1,ISEXTSS
          ISX=IEXSS(IS)
          DO L=1,LEVA
            VSS(:)=VSS(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
!
!     * THE SAME AS ABOVE FOR INTERNALLY MIXED AEROSOL.
!
      IF ( ISINTOC > 0 ) THEN
        DO IS=1,ISINTOC
          ISX=IINOC(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTOC) &
                -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTOC))/DT
            VOA(:)=VOA(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTBC > 0 ) THEN
        DO IS=1,ISINTBC
          ISX=IINBC(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTBC) &
                -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTBC))/DT
            VBC(:)=VBC(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTSO4 > 0 ) THEN
        DO IS=1,ISINTSO4
          ISX=IINSO4(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTSO4) &
                -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTSO4))/DT
            VSU(:)=VSU(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTMD > 0 ) THEN
        DO IS=1,ISINTMD
          ISX=IINMD(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTMD) &
                -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTMD))/DT
            VMD(:)=VMD(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          ISX=IINSS(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTSS) &
                -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTSS))/DT
            VSS(:)=VSS(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
!
!     * DEALLOCATION.
!
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PEMAST)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIMAST)
        DEALLOCATE(PIFRCT)
      ENDIF
!
      END SUBROUTINE DIAGFLX
