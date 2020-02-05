!>    \file
!>
!>    \brief Rate coefficient for condensation of H2SO4 onto 
!>    pre-existing aerosol (CNDGP, IN 1/S)
!>    
!>    \author
!>    K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE GRWTRM(CNDGP,CGR1,CGR2,CT1,CT2,PN0,ANUM,WETRC, &
                        DRYRC,DRYR,DDN,PHI0,PSI,PHISS,DPHIS, &
                        FRP,DFSO4,WRAT,RHOA,LEVA,ILGA,ISEC)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * APR 17/2015 - K.VONSALZEN   CHANGES TO SUPPORT SINGLE PRECISION
!     * NOV 17/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDCODE
      USE FPDEF
!
      IMPLICIT NONE
!
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CNDGP !< Rate coefficient for 
                                                                !< condensation of H2SO4 onto
                                                                !< pre-existing aerosol \f$[1/sec]\f$
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CT1 !< Term for calculation of section-mean 
                                                              !< condensation rate. 
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CT2 !< Term for calculation of section-mean
                                                              !< condensation rate.
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CGR1 !< Term for calculation of growth factor 
                                                           !< (CG, \f$[m^5/kg/s]\f$)
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: CGR2 !< Term for calculation of growth factor
                                                           !< (CG, \f$[m^5/kg/s]\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: ANUM 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRC !< Radius for total (wet), externally 
                                                           !< mixed aerosol particles \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DDN !< (Dry) particle density \f$[kg/m^3]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0 !< Third PLA size distribution parameter 
                                                          !< (\f$\phi_{0,i}\f$, width)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI !< Second PLA size distribution parameter 
                                                         !< (\f$\psi_{i}\f$, mode size)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHISS !< Dry particle size \f$(ln(Rp/R0))\f$ at the 
                                                           !< boundaries of the size sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHIS !< Section width
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< First PLA size distribution parameter 
                                                         !< (\f$n_{0,i}\f$, amplitude)
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: DFSO4 !< Diffusivity of H2SO4
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: FRP !< Mean free path of H2SO4
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA !< Air density \f$[kg/m^3]\f$ 
      REAL, INTENT(IN), DIMENSION(ISEC) :: DRYRC !< Dry particle radius in the centres of the size sections \f$[m]\f$
      REAL, INTENT(IN), DIMENSION(ISEC+1) :: DRYR !< (Dry) particle radius \f$[m]\f$
      REAL, INTENT(IN) :: WRAT !< ratio of molecular weight of (NH4)2SO4 to molecular weight of sulphuric acid
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!
!     INTERNAL WORK VARIABLES
!
      REAL(R8), DIMENSION(ILGA,LEVA,ISEC) :: DBL  
      INTEGER :: IL, IS, ISEC, L
      REAL :: AFL, RMOM1, RMOM2
      REAL(R8) :: FGR,WETRL,WETRR,AKNL,AKNR,FNL,FNR,ANL,ANR,DR,DAFDR, &
                  CTERM
!
!     * INTRINSIC FUNCTIONS.
!
      REAL(R8) :: ZFN,ZAN,AG1,AG2
      ZFN(AG1)=(1.+AG1)/(1.+1.71*AG1+1.33*AG1*AG1)
      ZAN(AG1,AG2)=1./(1.+1.33*AG1*AG2*(1./ACE-1.))
!
!-----------------------------------------------------------------------
!
      CGR1=0.
      CGR2=0.
      CT1=0.
      CT2=0.
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY ) THEN
          FGR=WETRC(IL,L,IS)/DRYRC(IS)
!
!>        Term A*F in growth equation at lower and upper boundaries
!>        of the section from linearization.
!
          WETRL=FGR*DRYR(IS)
          AKNL=FRP(IL,L)/WETRL
          FNL=ZFN(AKNL)
          ANL=ZAN(AKNL,FNL)
          WETRR=FGR*DRYR(IS+1)
          AKNR=FRP(IL,L)/WETRR
          FNR=ZFN(AKNR)
          ANR=ZAN(AKNR,FNR)
          AFL=FNL*ANL
          DR=DRYR(IS+1)-DRYR(IS)
          DAFDR=(FNR*ANR-AFL)/DR
!
!>        Terms for calculation of section-mean condensation rate.
!
          CTERM=4.*YPI*DFSO4(IL,L)*FGR*RHOA(IL,L)
          CT1(IL,L,IS)=CTERM*(AFL-DAFDR*DRYR(IS))
          CT2(IL,L,IS)=CTERM*DAFDR
!
!>        Terms for calculation of growth factor (CG,\f$[m^5/kg/sec]\f$).
!
          CTERM=DFSO4(IL,L)*FGR*WRAT/DDN(IL,L,IS)
          CGR1(IL,L,IS)=CTERM*(AFL-DAFDR*DRYR(IS))
          CGR2(IL,L,IS)=CTERM*DAFDR
        ENDIF
      ENDDO
      ENDDO
      ENDDO
      RMOM1=1.
      RMOM2=2.
      DBL=PN0
      CNDGP=DBL*(CT1*SDINT(PHI0,PSI,RMOM1,PHISS,DPHIS,ILGA,LEVA,ISEC) &
                +CT2*SDINT(PHI0,PSI,RMOM2,PHISS,DPHIS,ILGA,LEVA,ISEC))
      CNDGP=MAX(0._R8,CNDGP)
!
      END SUBROUTINE GRWTRM
