!>    \file
!>    \brief Generates aerosol size distribution information for initialization  
!>           of PLA calculations based on specified lognormal size disribution 
!>           information as input
!
!-----------------------------------------------------------------------
      SUBROUTINE GENINIT
!
      USE SDINFO, ONLY : CEMODR,CENUM,CESIG,CIMFR,CIMODR,CINUM,CISIG
      USE SDPARM, ONLY : AEXTF,AINTF,ISAEXT,ISAINT,KEXT,KINT,KPEXT,KPINT, &
                         PEDPHIS,PEISMAX,PEISMIN,PEPHISS, &
                         PIDPHIS,PIISMAX,PIISMIN,PIPHISS, &
                         R0,SEXTF,YCNST,YLARGE,YNA,YPI,YSMALL
!
      IMPLICIT NONE
!
!     * PLA PARAMETERS
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDDNT,PIDDNT
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEN0T,PEPHI0T,PEPSIT, &
                                             PENUMT,PEMAST, &
                                             PIN0T,PIPHI0T,PIPSIT, &
                                             PINUMT,PIMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIMASST,PIFRCT
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDPHI0,PEPHIS0, &
                                             PIDPHI0,PIPHIS0
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDPHI0T,PEPHIS0T, &
                                             PIDPHI0T,PIPHIS0T
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEN0,PEPHI0,PEPSI,PENUM, &
                                             PEMAS,PEDDN, &
                                             PIN0,PIPHI0,PIPSI,PINUM, &
                                             PIMAS,PIDDN
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRC
      REAL, ALLOCATABLE, DIMENSION(:,:) :: CORNT,CORMT,RESNT,RESMT
      REAL, ALLOCATABLE, DIMENSION(:,:) :: PENUMR,PEMASR,PINUMR,PIMASR
      REAL, ALLOCATABLE, DIMENSION(:,:) :: PENUMD,PEMASD,PINUMD,PIMASD
      REAL, ALLOCATABLE, DIMENSION(:) :: TMPSDN
      CHARACTER(LEN=2) :: CFNX,CFKX,CFIS
!
      INTEGER, PARAMETER :: ISDBIN=300
      INTEGER, PARAMETER :: ISDBINM=ISDBIN-1 ! NUMBER OF DIAGNOSTIC BINS
      REAL, DIMENSION(ISDBIN) :: FPHIS0,FDPHI0
      INTEGER :: NUOUT1, NUOUT2, NUOUT3, NUOUT4, &
                 NPNT, KEXTT, KINTT, IMODEE, IMODEI
      INTEGER :: IM, IS, ISD, KX, NP, NX
      REAL :: RMSEE, RMSEI, &
              FPH, FPH1, FPH2, &
              FPHIE, FPHIT, FPHIS, FDPHI0S 
!
!     * INPUT/OUTPUT FILE UNIT NUMBERS.
!
      DATA NUOUT1 /10/
      DATA NUOUT2 /11/
      DATA NUOUT3 /12/
      DATA NUOUT4 /13/
!
!-----------------------------------------------------------------------
!     * SIZE DISTRIBUTION DATA.
!
      CALL SDINP(NPNT,KEXTT,KINTT,IMODEE,IMODEI)
!
!    Check input information.
!
      IF ( KINTT /= KINT .OR. KEXTT /= KEXT ) THEN
        CALL XIT('MAIN',-1)
      ENDIF
!
!     * ALLOCATE MEMORY.
!
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEPHIS0(NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEDPHI0(NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEDDN  (NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEN0   (NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEPHI0 (NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEPSI  (NPNT,IMODEE,ISAEXT))
        ALLOCATE(PENUM  (NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEMAS  (NPNT,IMODEE,ISAEXT))
        ALLOCATE(PEPHIS0T(NPNT,1,ISAEXT))
        ALLOCATE(PEDPHI0T(NPNT,1,ISAEXT))
        ALLOCATE(PEN0T  (NPNT,1,ISAEXT))
        ALLOCATE(PEPHI0T(NPNT,1,ISAEXT))
        ALLOCATE(PEPSIT (NPNT,1,ISAEXT))
        ALLOCATE(PENUMT (NPNT,1,ISAEXT))
        ALLOCATE(PEMAST (NPNT,1,ISAEXT))
        ALLOCATE(PEDDNT (NPNT,1,ISAEXT))
        ALLOCATE(PENUMR (NPNT,ISDBINM))
        ALLOCATE(PEMASR (NPNT,ISDBINM))
        ALLOCATE(PENUMD (NPNT,ISDBINM))
        ALLOCATE(PEMASD (NPNT,ISDBINM))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIPHIS0(NPNT,IMODEI,ISAINT))
        ALLOCATE(PIDPHI0(NPNT,IMODEI,ISAINT))
        ALLOCATE(PIDDN  (NPNT,IMODEI,ISAINT))
        ALLOCATE(PIN0   (NPNT,IMODEI,ISAINT))
        ALLOCATE(PIPHI0 (NPNT,IMODEI,ISAINT))
        ALLOCATE(PIPSI  (NPNT,IMODEI,ISAINT))
        ALLOCATE(PINUM  (NPNT,IMODEI,ISAINT))
        ALLOCATE(PIMAS  (NPNT,IMODEI,ISAINT))
        ALLOCATE(PIFRC  (NPNT,IMODEI,ISAINT,KINT))
        ALLOCATE(PIPHIS0T(NPNT,1,ISAINT))
        ALLOCATE(PIDPHI0T(NPNT,1,ISAINT))
        ALLOCATE(PIN0T  (NPNT,1,ISAINT))
        ALLOCATE(PIPHI0T(NPNT,1,ISAINT))
        ALLOCATE(PIPSIT (NPNT,1,ISAINT))
        ALLOCATE(PINUMT (NPNT,1,ISAINT))
        ALLOCATE(PIMAST (NPNT,1,ISAINT))
        ALLOCATE(PIMASST(NPNT,1,ISAINT,KINT))
        ALLOCATE(PIFRCT (NPNT,1,ISAINT,KINT))
        ALLOCATE(PIDDNT (NPNT,1,ISAINT))
        ALLOCATE(PINUMR (NPNT,ISDBINM))
        ALLOCATE(PIMASR (NPNT,ISDBINM))
        ALLOCATE(PINUMD (NPNT,ISDBINM))
        ALLOCATE(PIMASD (NPNT,ISDBINM))
      ENDIF
      ALLOCATE(TMPSDN(NPNT))
!
!-----------------------------------------------------------------------
!     Aerosol size information.
!
      DO IS=1,ISAEXT
        PEDPHI0(:,:,IS)=PEDPHIS(IS)
        PEPHIS0(:,:,IS)=PEPHISS(IS)
        PEDPHI0T(:,:,IS)=PEDPHIS(IS)
        PEPHIS0T(:,:,IS)=PEPHISS(IS)
      ENDDO
      DO IS=1,ISAINT
        PIDPHI0(:,:,IS)=PIDPHIS(IS)
        PIPHIS0(:,:,IS)=PIPHISS(IS)
        PIDPHI0T(:,:,IS)=PIDPHIS(IS)
        PIPHIS0T(:,:,IS)=PIPHISS(IS)
      ENDDO
!
!     Dry particle densities for externally mixed aerosol types.
!
      DO IS=1,ISAEXT
        KX=SEXTF%ISAER(IS)%ITYP
        PEDDN  (:,:,IS)=AEXTF%TP(KX)%DENS
      ENDDO
!
!     Initialize dry particle densities for internally mixed
!     aerosol types. the densities are later calculated as a
!     function of aerosol mass.
!
      DO IS=1,ISAINT
        PIDDN  (:,:,IS)=YNA
      ENDDO
!
!-----------------------------------------------------------------------
!     PLA size distribution parameters.
!
      IF ( KEXT > 0 ) THEN
        DO IS=1,ISAEXT
          KX=SEXTF%ISAER(IS)%ITYP
          PEN0(:,:,IS)=CENUM(:,:,KX)*1.E+06 &
                      /(SQRT(2.*YPI)*LOG(CESIG(:,:,KX)))
          PEPHI0(:,:,IS)=LOG((CEMODR(:,:,KX)*1.E-06)/R0)
          PEPSI(:,:,IS)=1./(2.*LOG(CESIG(:,:,KX))**2)
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        DO KX=1,KINT
        DO IS=1,ISAINT
          PIN0(:,:,IS)=CINUM(:,:)*1.E+06 &
                      /(SQRT(2.*YPI)*LOG(CISIG(:,:)))
          PIPHI0(:,:,IS)=LOG((CIMODR(:,:)*1.E-06)/R0)
          PIPSI(:,:,IS)=1./(2.*LOG(CISIG(:,:))**2)
          PIFRC(:,:,IS,KX)=CIMFR(:,:,KX)
        ENDDO
        ENDDO
      ENDIF
!
!     Write PLA parameters for each mode.
!
      OPEN(NUOUT1,FILE='OUT1')
      WRITE(NUOUT1,'(A5)') '&INIT'
      WRITE(NUOUT1,'(1X)')
      WRITE(NUOUT1,'(A8)') 'SDIMOD=1'
      WRITE(NUOUT1,'(1X)')
      IF ( KEXT > 0 ) THEN
        NX=0
        DO NP=1,NPNT
        DO IM=1,IMODEE
          NX=NX+1
          IF ( NX < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NX < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO KX=1,KEXT
          DO IS=1,AEXTF%TP(KX)%ISEC
            IF ( KX < 10 ) THEN
              CFKX='I1'
            ELSE IF ( KX < 100 ) THEN
              CFKX='I2'
            ELSE
              CFKX='I3'
            ENDIF
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT1, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NX,')%TP(',KX,')%PN0(',IS,')=',PEN0(NP,IM,IS)
            WRITE(NUOUT1, &
               '(A5,'//CFNX//',A5,'//CFKX//',A8,'//CFIS//',A2,E15.9)') &
               'BEXT(',NX,')%TP(',KX,')%PPHI0(',IS,')=',PEPHI0(NP,IM,IS)
            WRITE(NUOUT1, &
               '(A5,'//CFNX//',A5,'//CFKX//',A7,'//CFIS//',A2,E15.9)') &
               'BEXT(',NX,')%TP(',KX,')%PPSI(',IS,')=',PEPSI(NP,IM,IS)
            WRITE(NUOUT1,'(1X)')
          ENDDO
          ENDDO
        ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        NX=0
        DO NP=1,NPNT
        DO IM=1,IMODEI
          NX=NX+1
          IF ( NX < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NX < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO IS=1,ISAINT
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT1, &
                '(A5,'//CFNX//',A6,'//CFIS//',A2,E15.9)') &
                 'BINT(',NX,')%PN0(',IS,')=',PIN0(NP,IM,IS)
            WRITE(NUOUT1, &
                '(A5,'//CFNX//',A8,'//CFIS//',A2,E15.9)') &
                 'BINT(',NX,')%PPHI0(',IS,')=',PIPHI0(NP,IM,IS)
            WRITE(NUOUT1, &
                '(A5,'//CFNX//',A7,'//CFIS//',A2,E15.9)') &
                 'BINT(',NX,')%PPSI(',IS,')=',PIPSI(NP,IM,IS)
            DO KX=1,KINT
              IF ( KX < 10 ) THEN
                CFKX='I1'
              ELSE IF ( KX < 100 ) THEN
                CFKX='I2'
              ELSE
                CFKX='I3'
              ENDIF
              WRITE(NUOUT1, &
              '(A5,'//CFNX//',A5,'//CFKX//',A7,'//CFIS//',A2,E15.9)') &
              'BINT(',NX,')%TP(',KX,')%CONC(',IS,')=',PIFRC(NP,IM,IS,KX)
            ENDDO
            WRITE(NUOUT1,'(1X)')
          ENDDO
        ENDDO
        ENDDO
      ENDIF
      WRITE(NUOUT1,'(A1)') '/'
      CLOSE(NUOUT1)
!
!-----------------------------------------------------------------------
!     Get dry particle density (internally mixed aerosol).
!
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDN,PIFRC,NPNT,IMODEI)
!
!     Convert PLA parameters to mass and number.
!
      IF ( ISAEXT > 0 ) &
        CALL PLA2NM(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                    PEDDN,NPNT,IMODEE,ISAEXT)
      IF ( ISAINT > 0 ) &
        CALL PLA2NM(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0, &
                    PIDDN,NPNT,IMODEI,ISAINT)
!
!     Add size distributions from each mode.
!
      IF ( KEXT > 0 ) THEN
        PENUMT=0.
        PEMAST=0.
        DO IM=1,IMODEE
          PENUMT(:,1,:)=PENUMT(:,1,:)+PENUM(:,IM,:)
          PEMAST(:,1,:)=PEMAST(:,1,:)+PEMAS(:,IM,:)
        ENDDO
        PRINT*,'TOTAL EXT. NUMBER = ',SUM(PENUMT(1,1,:))/1.E+06
        PRINT*,'TOTAL EXT. MASS   = ',SUM(PEMAST(1,1,:))*1.E+09
      ENDIF
      DO IS=1,ISAEXT
        KX=SEXTF%ISAER(IS)%ITYP
        PEDDNT(:,1,IS)=AEXTF%TP(KX)%DENS
      ENDDO
      IF ( KINT > 0 ) THEN
        PINUMT=0.
        PIMAST=0.
        PIMASST=0.
        DO IM=1,IMODEI
          PINUMT(:,1,:)=PINUMT(:,1,:)+PINUM(:,IM,:)
          PIMAST(:,1,:)=PIMAST(:,1,:)+PIMAS(:,IM,:)
          DO KX=1,KINT
            PIMASST(:,1,:,KX)=PIMASST(:,1,:,KX) &
                           +PIFRC(:,IM,:,KX)*PIMAS(:,IM,:)
          ENDDO
        ENDDO
        PRINT*,'TOTAL INT. NUMBER = ',SUM(PINUMT(1,1,:))/1.E+06
        PRINT*,'TOTAL INT. MASS   = ',SUM(PIMAST(1,1,:))*1.E+09
        DO KX=1,KINT
          WHERE ( PIMAST(:,1,:) > YSMALL )
            PIFRCT(:,1,:,KX)=PIMASST(:,1,:,KX)/PIMAST(:,1,:)
          ELSEWHERE
            PIFRCT(:,1,:,KX)=0.
          ENDWHERE
        ENDDO
      ENDIF
      PRINT*,' '
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDNT,PIFRCT,NPNT,1)
!
!     Write mass and number size distributions for all modes.
!
      OPEN(NUOUT2,FILE='OUT2')
      WRITE(NUOUT2,'(A5)') '&INIT'
      WRITE(NUOUT2,'(1X)')
      WRITE(NUOUT2,'(A8)') 'SDIMOD=2'
      WRITE(NUOUT2,'(1X)')
      IF ( KEXT > 0 ) THEN
        DO NP=1,NPNT
          IF ( NP < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NP < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO KX=1,KEXT
          DO IS=1,AEXTF%TP(KX)%ISEC
            IF ( KX < 10 ) THEN
              CFKX='I1'
            ELSE IF ( KX < 100 ) THEN
              CFKX='I2'
            ELSE
              CFKX='I3'
            ENDIF
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT2, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%NUM(',IS,')=',PENUMT(NP,1,IS)
            WRITE(NUOUT2, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%MAS(',IS,')=',PEMAST(NP,1,IS)
            WRITE(NUOUT2,'(1X)')
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        DO NP=1,NPNT
          IF ( NP < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NP < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO IS=1,ISAINT
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT2, &
               '(A5,'//CFNX//',A6,'//CFIS//',A2,E15.9)') &
               'BINT(',NP,')%NUM(',IS,')=',PINUMT(NP,1,IS)
            DO KX=1,KINT
              IF ( KX < 10 ) THEN
                CFKX='I1'
              ELSE IF ( KX < 100 ) THEN
                CFKX='I2'
              ELSE
                CFKX='I3'
              ENDIF
              WRITE(NUOUT2, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BINT(',NP,')%TP(',KX,')%MAS(',IS,')=', &
                  PIMAST(NP,1,IS)*PIFRCT(NP,1,IS,KX)
            ENDDO
            WRITE(NUOUT2,'(1X)')
          ENDDO
        ENDDO
      ENDIF
      WRITE(NUOUT2,'(A1)') '/'
      CLOSE(NUOUT2)
!
!-----------------------------------------------------------------------
!     Make aerosol number and mass adjustments.
!
      ALLOCATE(RESMT(NPNT,1))
      ALLOCATE(RESNT(NPNT,1))
      ALLOCATE(CORMT(NPNT,1))
      ALLOCATE(CORNT(NPNT,1))
      IF ( ISAEXT > 0 ) THEN
        CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PENUMT,PEMAST,PEDDNT, &
                    PEISMIN,PEISMAX,PEPHISS,PEDPHIS,NPNT,1,ISAEXT)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PINUMT,PIMAST,PIDDNT, &
                    PIISMIN,PIISMAX,PIPHISS,PIDPHIS,NPNT,1,ISAINT)
      ENDIF
!
!-----------------------------------------------------------------------
!     Convert input number and mass mixing ratios to PLA
!     parameters.
!
      IF ( ISAEXT > 0 ) THEN
        CALL NM2PLA(PEN0T,PEPHI0T,PEPSIT,RESNT,RESMT,PENUMT,PEMAST, &
                    PEDDNT,PEPHISS,PEDPHIS,PEPHIS0T,PEDPHI0T, &
                    NPNT,1,ISAEXT,KPEXT)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        CALL NM2PLA(PIN0T,PIPHI0T,PIPSIT,RESNT,RESMT,PINUMT,PIMAST, &
                    PIDDNT,PIPHISS,PIDPHIS,PIPHIS0T,PIDPHI0T, &
                    NPNT,1,ISAINT,KPINT)
      ENDIF
!
!     Write PLA parameters for all modes.
!
      OPEN(NUOUT3,FILE='OUT3')
      WRITE(NUOUT3,'(A5)') '&INIT'
      WRITE(NUOUT3,'(1X)')
      WRITE(NUOUT3,'(A8)') 'SDIMOD=1'
      WRITE(NUOUT3,'(1X)')
      IF ( KEXT > 0 ) THEN
        DO NP=1,NPNT
          IF ( NP < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NP < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO KX=1,KEXT
          DO IS=1,AEXTF%TP(KX)%ISEC
            IF ( KX < 10 ) THEN
              CFKX='I1'
            ELSE IF ( KX < 100 ) THEN
              CFKX='I2'
            ELSE
              CFKX='I3'
            ENDIF
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT3, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%PN0(',IS,')=',PEN0T(NP,1,IS)
            WRITE(NUOUT3, &
               '(A5,'//CFNX//',A5,'//CFKX//',A8,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%PPHI0(',IS,')=',PEPHI0T(NP,1,IS)
            WRITE(NUOUT3, &
               '(A5,'//CFNX//',A5,'//CFKX//',A7,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%PPSI(',IS,')=',PEPSIT(NP,1,IS)
            WRITE(NUOUT3,'(1X)')
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        DO NP=1,NPNT
          IF ( NP < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NP < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO IS=1,ISAINT
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT3, &
                '(A5,'//CFNX//',A6,'//CFIS//',A2,E15.9)') &
                 'BINT(',NP,')%PN0(',IS,')=',PIN0T(NP,1,IS)
            WRITE(NUOUT3, &
                '(A5,'//CFNX//',A8,'//CFIS//',A2,E15.9)') &
                 'BINT(',NP,')%PPHI0(',IS,')=',PIPHI0T(NP,1,IS)
            WRITE(NUOUT3, &
                '(A5,'//CFNX//',A7,'//CFIS//',A2,E15.9)') &
                 'BINT(',NP,')%PPSI(',IS,')=',PIPSIT(NP,1,IS)
            DO KX=1,KINT
              IF ( KX < 10 ) THEN
                CFKX='I1'
              ELSE IF ( KX < 100 ) THEN
                CFKX='I2'
              ELSE
                CFKX='I3'
              ENDIF
              WRITE(NUOUT3, &
              '(A5,'//CFNX//',A5,'//CFKX//',A7,'//CFIS//',A2,E15.9)') &
              'BINT(',NP,')%TP(',KX,')%CONC(',IS,')=',PIFRCT(NP,1,IS,KX)
            ENDDO
            WRITE(NUOUT3,'(1X)')
          ENDDO
        ENDDO
      ENDIF
      WRITE(NUOUT3,'(A1)') '/'
      CLOSE(NUOUT3)
!
!-----------------------------------------------------------------------
!     Get dry particle density (internally mixed aerosol).
!
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDNT,PIFRCT,NPNT,1)
!
!     Convert PLA parameters to mass and number.
!
      IF ( ISAEXT > 0 ) &
        CALL PLA2NM(PENUMT,PEMAST,PEN0T,PEPHI0T,PEPSIT,PEPHIS0T, &
                    PEDPHI0T,PEDDNT,NPNT,1,ISAEXT)
      IF ( ISAINT > 0 ) &
        CALL PLA2NM(PINUMT,PIMAST,PIN0T,PIPHI0T,PIPSIT,PIPHIS0T, &
                    PIDPHI0T,PIDDNT,NPNT,1,ISAINT)
!
!     Write mass and number size distributions for all modes.
!
      OPEN(NUOUT4,FILE='OUT4')
      WRITE(NUOUT4,'(A5)') '&INIT'
      WRITE(NUOUT4,'(1X)')
      WRITE(NUOUT4,'(A8)') 'SDIMOD=2'
      WRITE(NUOUT4,'(1X)')
      IF ( KEXT > 0 ) THEN
        DO NP=1,NPNT
          IF ( NP < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NP < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO KX=1,KEXT
          DO IS=1,AEXTF%TP(KX)%ISEC
            IF ( KX < 10 ) THEN
              CFKX='I1'
            ELSE IF ( KX < 100 ) THEN
              CFKX='I2'
            ELSE
              CFKX='I3'
            ENDIF
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT4, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%NUM(',IS,')=',PENUMT(NP,1,IS)
            WRITE(NUOUT4, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%MAS(',IS,')=',PEMAST(NP,1,IS)
            WRITE(NUOUT4,'(1X)')
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        DO NP=1,NPNT
          IF ( NP < 10 ) THEN
            CFNX='I1'
          ELSE IF ( NP < 100 ) THEN
            CFNX='I2'
          ELSE
            CFNX='I3'
          ENDIF
          DO IS=1,ISAINT
            IF ( IS < 10 ) THEN
              CFIS='I1'
            ELSE IF ( IS < 100 ) THEN
              CFIS='I2'
            ELSE
              CFIS='I3'
            ENDIF
            WRITE(NUOUT4, &
               '(A5,'//CFNX//',A6,'//CFIS//',A2,E15.9)') &
               'BINT(',NP,')%NUM(',IS,')=',PINUMT(NP,1,IS)
            DO KX=1,KINT
              IF ( KX < 10 ) THEN
                CFKX='I1'
              ELSE IF ( KX < 100 ) THEN
                CFKX='I2'
              ELSE
                CFKX='I3'
              ENDIF
              WRITE(NUOUT4, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BINT(',NP,')%TP(',KX,')%MAS(',IS,')=', &
                  PIMAST(NP,1,IS)*PIFRCT(NP,1,IS,KX)
            ENDDO
            WRITE(NUOUT4,'(1X)')
          ENDDO
        ENDDO
      ENDIF
      WRITE(NUOUT4,'(A1)') '/'
      CLOSE(NUOUT4)
!
!-----------------------------------------------------------------------
!     Width of diagnostic sections. The size range covered
!     by the diagnostic size distribution spans the range from
!     the smallest to the largest simulated particle size for
!     internally and externally mixed aerosol.
!
      FPHIS= YLARGE
      FPHIE=-YLARGE
      IF ( ISAINT > 0 ) THEN
        FPHIS=LOG(AINTF%RADB/R0)
        FPHIE=FPHIS+ISAINT*AINTF%DPSTAR
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        DO KX=1,KEXT
          FPHIT=LOG(AEXTF%TP(KX)%RADB/R0)
          FPHIS=MIN(FPHIT,FPHIS)
          FPHIE=MAX(FPHIT+REAL(AEXTF%TP(KX)%ISEC)*AEXTF%TP(KX)%DPSTAR, &
                                                                 FPHIE)
        ENDDO
      ENDIF
      FDPHI0S=(FPHIE-FPHIS)/REAL(ISDBIN)
      FDPHI0=FDPHI0S
!
!     Get particle sizes corresponding to section boundaries.
!
      FPHIS0(1)=FPHIS
      DO IS=2,ISDBIN
        FPHIS0(IS)=FPHIS0(1)+REAL(IS-1)*FDPHI0(IS-1)
      ENDDO
!
!     Get diagnostic size distribution for input data.
!
      IF ( KEXT > 0 ) THEN
        PENUMR=0.
        PEMASR=0.
        DO IM=1,IMODEE
        DO IS=1,ISAEXT
        DO ISD=1,ISDBIN-1
          FPH1=PEPHISS(IS)
          FPH2=PEPHISS(IS)+PEDPHIS(IS)
          FPH=0.5*(FPHIS0(ISD)+FPHIS0(ISD+1))
          IF ( FPH >= FPH1 .AND. FPH <= FPH2 ) THEN
            TMPSDN=PEN0(:,IM,IS)*EXP(-PEPSI(:,IM,IS)*(FPH &
                                                  -PEPHI0(:,IM,IS))**2)
            PENUMR(:,ISD)=PENUMR(:,ISD)+TMPSDN
            PEMASR(:,ISD)=PEMASR(:,ISD) &
                         +YCNST*PEDDN(:,IM,IS)*TMPSDN*(R0*EXP(FPH))**3
          ENDIF
        ENDDO
        ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        PINUMR=0.
        PIMASR=0.
        DO IM=1,IMODEI
        DO IS=1,ISAINT
        DO ISD=1,ISDBIN-1
          FPH1=PIPHISS(IS)
          FPH2=PIPHISS(IS)+PIDPHIS(IS)
          FPH=0.5*(FPHIS0(ISD)+FPHIS0(ISD+1))
          IF ( FPH >= FPH1 .AND. FPH <= FPH2 ) THEN
            TMPSDN=PIN0(:,IM,IS)*EXP(-PIPSI(:,IM,IS)*(FPH &
                                                  -PIPHI0(:,IM,IS))**2)
            PINUMR(:,ISD)=PINUMR(:,ISD)+TMPSDN
            PIMASR(:,ISD)=PIMASR(:,ISD) &
                         +YCNST*PIDDN(:,IM,IS)*TMPSDN*(R0*EXP(FPH))**3
          ENDIF
        ENDDO
        ENDDO
        ENDDO
      ENDIF
!
!     Get diagnostic size distribution for model data.
!
      IF ( KEXT > 0 ) THEN
        PENUMD=0.
        PEMASD=0.
        DO IS=1,ISAEXT
        DO ISD=1,ISDBIN-1
          FPH1=PEPHISS(IS)
          FPH2=PEPHISS(IS)+PEDPHIS(IS)
          FPH=0.5*(FPHIS0(ISD)+FPHIS0(ISD+1))
          IF ( FPH >= FPH1 .AND. FPH <= FPH2 &
               .AND. ABS(PEPSIT(1,1,IS)-YNA) > YSMALL ) THEN
            TMPSDN=PEN0T(:,1,IS)*EXP(-PEPSIT(:,1,IS)*(FPH &
                                                  -PEPHI0T(:,1,IS))**2)
            PENUMD(:,ISD)=PENUMD(:,ISD)+TMPSDN
            PEMASD(:,ISD)=PEMASD(:,ISD) &
                         +YCNST*PEDDNT(:,1,IS)*TMPSDN*(R0*EXP(FPH))**3
          ENDIF
        ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        PINUMD=0.
        PIMASD=0.
        DO IS=1,ISAINT
        DO ISD=1,ISDBIN-1
          FPH1=PIPHISS(IS)
          FPH2=PIPHISS(IS)+PIDPHIS(IS)
          FPH=0.5*(FPHIS0(ISD)+FPHIS0(ISD+1))
          IF ( FPH >= FPH1 .AND. FPH <= FPH2 &
               .AND. ABS(PIPSIT(1,1,IS)-YNA) > YSMALL ) THEN
            TMPSDN=PIN0T(:,1,IS)*EXP(-PIPSIT(:,1,IS)*(FPH &
                                                  -PIPHI0T(:,1,IS))**2)
            PINUMD(:,ISD)=PINUMD(:,ISD)+TMPSDN
            PIMASD(:,ISD)=PIMASD(:,ISD) &
                         +YCNST*PIDDNT(:,1,IS)*TMPSDN*(R0*EXP(FPH))**3
          ENDIF
        ENDDO
        ENDDO
      ENDIF
!
!     Get RMS error.
!
      IF ( KEXT > 0 ) THEN
        RMSEE=0.
        DO ISD=1,ISDBINM
          RMSEE=RMSEE+(PENUMR(1,ISD)-PENUMD(1,ISD))**2
        ENDDO
        RMSEE=SQRT(RMSEE/REAL(ISDBINM))/1.E+06
        PRINT*,'RMS ERR. FOR EXT. NUMBER = ',RMSEE
        RMSEE=0.
        DO ISD=1,ISDBINM
          RMSEE=RMSEE+(PEMASR(1,ISD)-PEMASD(1,ISD))**2
        ENDDO
        RMSEE=SQRT(RMSEE/REAL(ISDBINM))*1.E+09
        PRINT*,'RMS ERR. FOR EXT. MASS   = ',RMSEE
      ENDIF
      IF ( KINT > 0 ) THEN
        RMSEI=0.
        DO ISD=1,ISDBINM
          RMSEI=RMSEI+(PINUMR(1,ISD)-PINUMD(1,ISD))**2
        ENDDO
        RMSEI=SQRT(RMSEI/REAL(ISDBINM))/1.E+06
        PRINT*,'RMS ERR. FOR INT. NUMBER = ',RMSEI
        RMSEI=0.
        DO ISD=1,ISDBINM
          RMSEI=RMSEI+(PIMASR(1,ISD)-PIMASD(1,ISD))**2
        ENDDO
        RMSEI=SQRT(RMSEI/REAL(ISDBINM))*1.E+09
        PRINT*,'RMS ERR. FOR INT. MASS   = ',RMSEI
      ENDIF
!
      END SUBROUTINE GENINIT
