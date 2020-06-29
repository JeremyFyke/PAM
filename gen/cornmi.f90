!>\file 
!>\brief Check and correct number and mass in each section of the size
!>       disributions in order to avoid invalid inputs to microphysics
!>       and/or chemistry calculations. This subroutine should be used
!>       for internally mixed aerosol species. In contrast to externally
!>       mixed aerosol, this subroutine will adjust the aerosol number
!>       concentration, if necessary.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE CORNMI (RESM,RESN,CORM,CORN,BNUM,BMASS,DRYDN, &
                         ISMIN,ISMAX,PHISS,DPHIS,ILGA,LEVA,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * MAR 08/2007 - K.VONSALZEN   SPLIT CODE FOR EXT. AND INT.
!     *                             MIXTURES (BASED ON CORNM)
!     * APR 07/2006 - K.VONSALZEN   COMPLETELY REVISED FOR USE WITH
!     *                             INTERNALLY AND EXTERNALLY MIXED
!     *                             TYPES OF AEROSOLS.
!     * DEC 11/2005 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RESM !<Mass residuum from numerical truncation in growth calculations
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: RESN !< Number residuum from numerical truncation in growth calculations
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: CORM !< Corrected mass
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA) :: CORN !< Corrected number
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISEC) :: BNUM !< Aerosol number concentration \f$[1/kg]\f$
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISEC) :: BMASS !< Aerosol number concentration \f$[kg/kg]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ISEC) :: PHISS !< Dry particle size \f$(ln(Rp/R0))\f$ at the boundaries of the size section
      REAL, INTENT(IN), DIMENSION(ISEC) :: DPHIS !< Section width
      INTEGER, INTENT(IN), DIMENSION(ISEC) :: ISMAX !< Maximum number of sections
      INTEGER, INTENT(IN), DIMENSION(ISEC) :: ISMIN !< Minimum number of sections
!
!     INTERNAL WORK VARIABLES
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: ANUM,AMASS,PHIHAT,ARG,TERM
      REAL, PARAMETER :: YSCAL=1.E+09
      REAL :: ONETHIRD, R0P, ACNST, RAT0, AMASST, RATR, ANUMT, TERMT
      INTEGER :: IS,I,K,L,IL,IBOFF
!
!-----------------------------------------------------------------------
!     * ALLOCATE WORK ARRAYS.
!
      ALLOCATE(ANUM  (ILGA,LEVA,ISEC))
      ALLOCATE(AMASS (ILGA,LEVA,ISEC))
      ALLOCATE(PHIHAT(ILGA,LEVA,ISEC))
      ALLOCATE(ARG   (ILGA,LEVA,ISEC))
      ALLOCATE(TERM  (ILGA,LEVA,ISEC))
!
!-----------------------------------------------------------------------
!     * INITIALIZATIONS.
!
      ONETHIRD=1./3.
      R0P=R0**3
      ACNST=YCNST*R0P*YSCAL
      RESN=0.
      RESM=0.
      CORN=0.
      CORM=0.
!
!-----------------------------------------------------------------------
!     * MAKE SURE THERE ARE ONLY POSITIVE VALUES FOR NUMBER AND MASS
!     * IN EACH SECTION. ALSO MAKE SURE THAT NUMBER AND MASS FALL
!     * INTO THE CORRECT SECTION BY CHECKING WHETHER THE RATIO
!     * MASS/NUMBER IS IN THE CORRECT RANGE, I.E. THE MAXIMUM AND
!     * MINIMUM POSSIBLE PARTICLE SIZES FOR DELTA-FUNCTION SIZE
!     * DISTRIBUTIONS ARE NOT SMALLER OR BIGGER THAN THE PARTICLE SIZE
!     * RANGE DEFINED BY THE BOUNDARIES OF THE SECTIONS. REMOVE OR
!     * ADD NUMBER IN CASE THERE IS NO PHYSICAL SOLUTION.
!
      ARG=YNA
      TERM=ACNST*DRYDN*BNUM
      AMASS=BMASS*YSCAL
      WHERE ( BNUM > YTINY .AND. BMASS > YTINY &
           .AND. 2+ABS(EXPONENT(AMASS) - EXPONENT(TERM)) &
           < MAXEXPONENT(AMASS) .AND. TERM/=0. )
        ARG=AMASS/TERM
      ENDWHERE
      ANUM=0.
      AMASS=0.
      WHERE ( ARG <= YTINY )
        ARG=1.
        ANUM=BNUM
        AMASS=BMASS
        BNUM =0.
        BMASS=0.
      ENDWHERE
      DO IS=1,ISEC
        RESN(:,:)=RESN(:,:)+ANUM (:,:,IS)
        RESM(:,:)=RESM(:,:)+AMASS(:,:,IS)
      ENDDO
      CORN = CORN+RESN
      CORM = CORM+RESM
      PHIHAT = LOG(ARG) / 3.0
!
!-----------------------------------------------------------------------
!     * RESIDUALS.
!
      ANUM =0.
      AMASS=0.
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( BNUM(IL,L,IS) > YTINY .AND. BMASS(IL,L,IS) > YTINY ) THEN
          RAT0=(PHIHAT(IL,L,IS)-PHISS(IS))/DPHIS(IS)
          IBOFF=INT(RAT0)
          IF ( RAT0 < 0. ) IBOFF=IBOFF-1
          IF ( IBOFF /= 0 ) THEN
            AMASST=BMASS(IL,L,IS)
            IF ( IBOFF > 0 ) THEN
              RATR=YSEC
            ELSE
              RATR=1.-YSEC
            ENDIF
            ANUMT=AMASST*YSCAL/(ACNST*DRYDN(IL,L,IS) &
                                   *EXP(3.*(RATR*DPHIS(IS)+PHISS(IS))))
            TERMT=ACNST*DRYDN(IL,L,IS)*ANUMT
            IF ( .NOT.(ANUMT > YTINY &
                 .AND. 2+ABS(EXPONENT(AMASST) - EXPONENT(TERMT)) &
                 < MAXEXPONENT(AMASST) .AND. TERMT/=0. ) ) THEN
              ANUMT=0.
              AMASST=0.
              RESN(IL,L)=RESN(IL,L)+BNUM (IL,L,IS)
              RESM(IL,L)=RESM(IL,L)+BMASS(IL,L,IS)
            ENDIF
            CORN(IL,L)=CORN(IL,L)-(ANUMT -BNUM (IL,L,IS))
            CORM(IL,L)=CORM(IL,L)-(AMASST-BMASS(IL,L,IS))
            BNUM (IL,L,IS)=ANUMT
            BMASS(IL,L,IS)=AMASST
          ENDIF
        ENDIF
      ENDDO
      ENDDO
      ENDDO
!
!-----------------------------------------------------------------------
!     * DEALLOCATE WORK ARRAYS.
!
      DEALLOCATE(ANUM)
      DEALLOCATE(AMASS)
      DEALLOCATE(PHIHAT)
      DEALLOCATE(ARG)
      DEALLOCATE(TERM)
!
      END SUBROUTINE CORNMI
