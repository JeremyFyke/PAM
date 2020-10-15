!>    \file
!>    \brief Initialization of aerosol size disribution  
!!
!!    @author K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE INITPHYS(XROW,SFRC,IAIND,NTRACP,ILG,IL1,IL2,ILEV, &
                          ILEVP1,MSGP1,MSGP2,NTRAC,IMODE,ITS)
!
      USE SDI,    ONLY : BEXT,BINT,CEXT,CINT,ISMAX,KMAX,NMAX,SDIMOD
      USE SDPARM, ONLY : AEXTF,IMFEX,IMSEX,INA,INFEX,INFIN,INSEX,INSIN, &
                         ISAEXT,ISAINT,KEXT,KINT,KPEXT,KPINT, &
                         NTRACS,NTRACT, &
                         PEDPHIS,PEISMAX,PEISMIN,PEPHISS, &
                         PIDPHIS,PIISMAX,PIISMIN,PIPHISS, &
                         SEXTF,SINTF,YNA,YSMALL
!
      IMPLICIT NONE
!
!     * INPUT ARRAYS AND SCALARS
!
      INTEGER, INTENT(IN), DIMENSION(NTRACP) :: IAIND !< Aerosol tracer index array
      INTEGER, INTENT(IN) :: ILG   !< Horizontal (lat/lon) grid cell index
      INTEGER, INTENT(IN) :: IL1   !< Start index of first horizontal grid cell 
      INTEGER, INTENT(IN) :: IL2   !< Index of last horizontal grid cell
      INTEGER, INTENT(IN) :: ILEV  !< Number of vertical grid cells 
      INTEGER, INTENT(IN) :: ILEVP1!< Number of vertical grid cells 
      INTEGER, INTENT(IN) :: IMODE !< mode number to determine initial aerosol size distribution 
      INTEGER, INTENT(IN) :: ITS   !< Number of time steps 
      INTEGER, INTENT(IN) :: MSGP1 !< Currently unused parameter
      INTEGER, INTENT(IN) :: MSGP2 !< Index of highest vertical grid cell 
      INTEGER, INTENT(IN) :: NTRAC !< Number of tracers 
      INTEGER, INTENT(IN) :: NTRACP !< Number of aerosol tracers 
!
!     * OUTPUT ARRAYS.
!
      REAL, INTENT(OUT), DIMENSION(ILG,ILEVP1,NTRAC) :: XROW !< Grid-cell mean tracer mass mixing ratio \f$[kg/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILG,ILEV,NTRAC) :: SFRC !< Clear/cloudy concentration difference
!
!     * LOCAL ARRAYS.
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: TRAC,TRRAT
      REAL, ALLOCATABLE, DIMENSION(:,:) :: RESMT,RESNT,CORMT,CORNT
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEDPHI0,PEPHIS0,PEDDN, &
                                             PIDPHI0,PIPHIS0,PIDDN
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEN0,PEPHI0,PEPSI,PENUM, &
                                             PEMAS, &
                                             PIN0,PIPHI0,PIPSI,PINUM, &
                                             PIMAS
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRC
      INTEGER, ALLOCATABLE, DIMENSION(:) :: INDH,INDV
!
!     INTERNAL WORK VARIABLES
!
      CHARACTER(LEN=2) :: CFNX,CFKX,CFIS
      INTEGER :: ILGA !< Number of grid points in the horizontal direction
      INTEGER :: LEVA !< Number of grid points in the vertical direction
      INTEGER :: IS, NP, KX, IST, N, NUOUT4, NS, NSAMPL,  NX, IMLIN, NS0, ILEVI, ISMOD
!
!     * CONTROL OF PLA METHOD. SWICH FOR RECALCULATION OF VARIANCE.
!
      LOGICAL, PARAMETER :: KRSPSI=.FALSE.
!
!-----------------------------------------------------------------------
!     * SIZE OF PLA ARRAYS.
!
      LEVA=ILEV
      ILGA=IL2-IL1+1
!
!     * ALLOCATE MEMORY FOR WORK ARRAYS.
!
      ALLOCATE(RESMT(ILGA,LEVA))
      ALLOCATE(RESNT(ILGA,LEVA))
      ALLOCATE(CORMT(ILGA,LEVA))
      ALLOCATE(CORNT(ILGA,LEVA))
      ALLOCATE(TRAC (ILGA,LEVA,NTRACT))
      ALLOCATE(TRRAT(ILGA,LEVA,NTRACT))
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEPHIS0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDPHI0(ILGA,LEVA,ISAEXT))
        ALLOCATE(PEDDN  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEN0   (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPHI0 (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEPSI  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PENUM  (ILGA,LEVA,ISAEXT))
        ALLOCATE(PEMAS  (ILGA,LEVA,ISAEXT))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIPHIS0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDPHI0(ILGA,LEVA,ISAINT))
        ALLOCATE(PIDDN  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIN0   (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPHI0 (ILGA,LEVA,ISAINT))
        ALLOCATE(PIPSI  (ILGA,LEVA,ISAINT))
        ALLOCATE(PINUM  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIMAS  (ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRC  (ILGA,LEVA,ISAINT,KINT))
      ENDIF
!
!-----------------------------------------------------------------------
!     Aerosol size information.
!
      DO IS=1,ISAEXT
        PEDPHI0(:,:,IS)=PEDPHIS(IS)
        PEPHIS0(:,:,IS)=PEPHISS(IS)
      ENDDO
      DO IS=1,ISAINT
        PIDPHI0(:,:,IS)=PIDPHIS(IS)
        PIPHIS0(:,:,IS)=PIPHISS(IS)
      ENDDO
!
!-----------------------------------------------------------------------
!     Input of parameters for initial size distributions
!     (from input file 'INIT').
!
      CALL SDINIT(NSAMPL,ISMOD)
      NS0=1
      IF ( IMODE == 0 ) THEN
        NS0=2
      ELSE IF ( IMODE == 1 ) THEN
        NSAMPL=1
      ELSE IF ( IMODE == 2 ) THEN
        CONTINUE
      ELSE IF ( IMODE == 3 ) THEN
        CONTINUE
      ELSE IF ( IMODE == 4 ) THEN
        NS0=1
        NSAMPL=LEVA
      ELSE IF ( IMODE == 5 ) THEN
        NS0=1
        NSAMPL=LEVA
      ELSE
        CALL XIT('INITPHYS',-3)
      ENDIF
!
!     Check if sufficient number of data points are available to
!     initalize concentrations in model.
!
      ILEVI=NSAMPL-NS0+1
      IF ( IMODE == 0 ) THEN
        IF ( ILEVI < LEVA ) CALL XIT('INITPHYS',-1)
      ELSE IF ( IMODE == 1 ) THEN
        IF ( LEVA /= 1 ) CALL XIT('INITPHYS',-2)
      ELSE IF ( IMODE == 3 ) THEN
        IF ( NS0 /= NSAMPL ) CALL XIT('INITPHYS',-3)
      ENDIF
!
!-----------------------------------------------------------------------
!     Copy initial size distributions into PLA arrays. It is assumed
!     that the first size disrtibution (index 1 in input file) is
!     the size distribution at cloud base, which is used if IMODE=1.
!     Otherwise, IMODE=0 means that indices > 1 are used to select
!     the atmospheric profile, and IMODE=2 means that all indices
!     are used to initialize the profiles. NS0 is the first index
!     to be selected and NSAMPL the number of points in the file.
!
      ALLOCATE(INDH(NS0:NSAMPL))
      ALLOCATE(INDV(NS0:NSAMPL))
      INDH=1
      INDV=INA
      IF ( IMODE /= 3 ) THEN
        IF ( IMODE == 4 ) THEN
          DO IS=1,ISMAX
            DO KX=1,KMAX
              CEXT(2:NMAX)%TP(KX)%PN0(IS)=CEXT(1)%TP(KX)%PN0(IS)
              CEXT(2:NMAX)%TP(KX)%PPHI0(IS)=CEXT(1)%TP(KX)%PPHI0(IS)
              CEXT(2:NMAX)%TP(KX)%PPSI(IS)=CEXT(1)%TP(KX)%PPSI(IS)
              CEXT(2:NMAX)%TP(KX)%NUM(IS)=CEXT(1)%TP(KX)%NUM(IS)
              CEXT(2:NMAX)%TP(KX)%MAS(IS)=CEXT(1)%TP(KX)%MAS(IS)
              CINT(2:NMAX)%TP(KX)%CONC(IS)=CINT(1)%TP(KX)%CONC(IS)
              CINT(2:NMAX)%TP(KX)%MAS(IS)=CINT(1)%TP(KX)%MAS(IS)
            ENDDO
            CINT(2:NMAX)%PN0(IS)=CINT(1)%PN0(IS)
            CINT(2:NMAX)%PPHI0(IS)=CINT(1)%PPHI0(IS)
            CINT(2:NMAX)%PPSI(IS)=CINT(1)%PPSI(IS)
            CINT(2:NMAX)%NUM(IS)=CINT(1)%NUM(IS)
          ENDDO
        ENDIF
        DO NX=NS0,NSAMPL
          INDV(NX)=LEVA-(NX-NS0)
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        CALL SDCOPYI(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIFRC, &
                     INDH,INDV,NSAMPL,NS0,ILGA,LEVA)
      ENDIF
      IF ( KEXT > 0 ) THEN
        CALL SDCOPYE(PENUM,PEMAS,PEN0,PEPHI0,PEPSI, &
                     INDH,INDV,NSAMPL,NS0,ILGA,LEVA)
      ENDIF
      DEALLOCATE(INDH)
      DEALLOCATE(INDV)
!
!     Dry particle densities for externally mixed aerosol types.
!
      DO IS=1,ISAEXT
        KX=SEXTF%ISAER(IS)%ITYP
        PEDDN(:,:,IS)=AEXTF%TP(KX)%DENS
      ENDDO
!
!     Density for internally mixed aerosol.
!
      IF ( ISAINT > 0 ) CALL SDDENS(PIDDN,PIFRC,ILGA,LEVA)
!
!     Convert input PLA parameters to number and mass concentrations
!     for externally mixed types of aerosols. This ensures that the
!     PLA variance parameter is consistent with the specified
!     variance. In the following, it is assumed that the input is
!     for dry air mass mixing ratios.
!
      IF ( ISMOD == 1 ) THEN
        IF ( ISAEXT > 0 ) &
          CALL PLA2NM(PENUM,PEMAS,PEN0,PEPHI0,PEPSI,PEPHIS0,PEDPHI0, &
                      PEDDN,ILGA,LEVA,ISAEXT)
        IF ( ISAINT > 0 ) &
          CALL PLA2NM(PINUM,PIMAS,PIN0,PIPHI0,PIPSI,PIPHIS0,PIDPHI0, &
                      PIDDN,ILGA,LEVA,ISAINT)
      ENDIF
      IF ( KRSPSI .OR. ISMOD==2 ) THEN
!
!       Check aerosol number and mass concentrations and correct,
!       if necessary.
!
        IF ( ISAEXT > 0 ) THEN
          CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PENUM,PEMAS,PEDDN, &
                      PEISMIN,PEISMAX,PEPHISS,PEDPHIS,ILGA,LEVA, &
                      ISAEXT)
        ENDIF
        IF ( ISAINT > 0 ) THEN
          CALL CORNMI(RESMT,RESNT,CORMT,CORNT,PINUM,PIMAS,PIDDN, &
                      PIISMIN,PIISMAX,PIPHISS,PIDPHIS,ILGA,LEVA, &
                      ISAINT)
        ENDIF
!
!       Retrieve basic PLA parameters.
!
        IF ( ISAEXT > 0 ) &
             CALL NM2PLA(PEN0,PEPHI0,PEPSI,RESNT,RESMT,PENUM,PEMAS, &
                         PEDDN,PEPHISS,PEDPHIS,PEPHIS0,PEDPHI0, &
                         ILGA,LEVA,ISAEXT,KPEXT)
        IF ( ISAINT > 0 ) &
             CALL NM2PLA(PIN0,PIPHI0,PIPSI,RESNT,RESMT,PINUM,PIMAS, &
                         PIDDN,PIPHISS,PIDPHIS,PIPHIS0,PIDPHI0, &
                         ILGA,LEVA,ISAINT,KPINT)
      ENDIF
!
!     Set concentrations to zero for undefined values.
!
      IF ( ISAEXT > 0 ) THEN
        WHERE ( PEN0(:,:,:) <= YSMALL )
          PENUM(:,:,:) = 0.
          PEMAS(:,:,:) = 0.
        ENDWHERE
      ENDIF
      IF ( ISAINT > 0 ) THEN
        WHERE ( PIN0(:,:,:) <= YSMALL )
          PINUM(:,:,:) = 0.
          PIMAS(:,:,:) = 0.
        ENDWHERE
      ENDIF
!
!     Write mass and number size distributions for all modes.
!
      NUOUT4=33
      OPEN(NUOUT4,FILE='OUT4X')
      WRITE(NUOUT4,'(A5)') '&INIT'
      WRITE(NUOUT4,'(1X)')
      WRITE(NUOUT4,'(A8)') 'SDIMOD=2'
      WRITE(NUOUT4,'(1X)')
      IF ( KEXT > 0 ) THEN
        DO NP=1,LEVA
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
               'BEXT(',NP,')%TP(',KX,')%NUM(',IS,')=',PENUM(1,NP,IS)
            WRITE(NUOUT4, &
               '(A5,'//CFNX//',A5,'//CFKX//',A6,'//CFIS//',A2,E15.9)') &
               'BEXT(',NP,')%TP(',KX,')%MAS(',IS,')=',PEMAS(1,NP,IS)
            WRITE(NUOUT4,'(1X)')
          ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF ( KINT > 0 ) THEN
        DO NP=1,LEVA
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
               'BINT(',NP,')%NUM(',IS,')=',PINUM(1,NP,IS)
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
                  PIMAS(1,NP,IS)*PIFRC(1,NP,IS,KX)
            ENDDO
            WRITE(NUOUT4,'(1X)')
          ENDDO
        ENDDO
      ENDIF
      WRITE(NUOUT4,'(A1)') '/'
      CLOSE(NUOUT4)
!
!-----------------------------------------------------------------------
!     Copy results into tracer fields.
!
      IF ( ISAEXT > 0 ) THEN
        TRAC(:,:,INSEX:INFEX)=PENUM
        TRAC(:,:,IMSEX:IMFEX)=PEMAS
      ENDIF
      IF ( ISAINT > 0 ) THEN
        TRAC(:,:,INSIN:INFIN)=PINUM
      ENDIF
      DO IS=1,ISAINT
      DO IST=1,SINTF%ISAER(IS)%ITYPT
        KX=SINTF%ISAER(IS)%ITYP(IST)
        IMLIN=SINTF%ISAER(IS)%ISM(IST)
        TRAC(:,:,IMLIN)=PIMAS(:,:,IS)*PIFRC(:,:,IS,KX)
      ENDDO
      ENDDO
      TRRAT=YNA
!
!     Pass information to atmospheric model.
!
      DO NS=1,NTRACS
        N=IAIND(NS)
        XROW(IL1:IL2,MSGP2:ILEVP1,N)=TRAC (1:ILGA,1:LEVA,NS)
        SFRC(IL1:IL2,MSGP1:ILEV,N)  =TRRAT(1:ILGA,1:LEVA,NS)
      ENDDO
!
!-----------------------------------------------------------------------
!     * MEMORY DEALLOCATION.
!
      DEALLOCATE(RESMT)
      DEALLOCATE(RESNT)
      DEALLOCATE(CORMT)
      DEALLOCATE(CORNT)
      DEALLOCATE(TRAC )
      DEALLOCATE(TRRAT)
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PEPHIS0)
        DEALLOCATE(PEDPHI0)
        DEALLOCATE(PEDDN  )
        DEALLOCATE(PEN0   )
        DEALLOCATE(PEPHI0 )
        DEALLOCATE(PEPSI  )
        DEALLOCATE(PENUM  )
        DEALLOCATE(PEMAS  )
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIPHIS0)
        DEALLOCATE(PIDPHI0)
        DEALLOCATE(PIDDN  )
        DEALLOCATE(PIN0   )
        DEALLOCATE(PIPHI0 )
        DEALLOCATE(PIPSI  )
        DEALLOCATE(PINUM  )
        DEALLOCATE(PIMAS  )
        DEALLOCATE(PIFRC  )
      ENDIF
!
      END SUBROUTINE INITPHYS
