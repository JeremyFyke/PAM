!>    \file
!>    \brief Calculation of size-dependent dust flux.
!! 
!!    @authors K. von Salzen and M. Lazare
!
!-----------------------------------------------------------------------
      SUBROUTINE DUSTP (PN0,PHI0,PSI,ILGA,ISEC, &
                        FLND,GT,SMFR,FN,ZSPD,USTARD, &
                        SUZ0,SLAI,SPOT,ST02,ST03,ST04,ST06, &
                        ST13,ST14,ST15,ST16,ST17, &
                        ISVDUST,DEFA,DEFC, &
                        FALL,FA10,FA2,FA1, &
                        DUWD,DUST,DUTH,USMK, &
                        DIAGMAS,DIAGNUM,ISDUST)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 05/2015 - M.LAZARE/     NEW VERSION FOR GCM18:
!     *               K.VONSALZEN.  - FLND PASSED IN INSTEAD OF {GC,MASK},
!     *                               FOR FRACTIONAL LAND MASK SUPPORT. THIS IS
!     *                               THEN PASSED ON IN CALL TO DUFCC.
!     *                               THIS ELIMINATES THE BUG WHERE HAD "MASK(IL).EQ.-0.5".
!     *                             - {ZSPD,USTARD} PASSED IN INSTEAD OF {SFCU,SFCV,GUST}
!     *                               BECAUSE THIS SCREEN-LEVEL QUANTITY
!     *                               ALREADY CALCULATED IN EARLIER ROUTINES.
!     * NOV 14/2013 - M.LAZARE      CUSCPLA PARAMETER VALUE DECLARATION
!     *                             REMOVED AND NO LONGER PASSED TO DUFCC.
!     * AUG 25/2009 - K.VONSALZEN   MODIFIED FOR AEROCOM SIZE PARAMETERS
!                                   AND EMISSION FLUX FROM BULK SCHEME.
!     * SEP  4/2008 - K.VONSALZEN   NEW
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDCODE
      USE DUPARM1
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA
      INTEGER, INTENT(IN) :: ISEC
      INTEGER, INTENT(IN) :: ISVDUST
      INTEGER, INTENT(IN) :: ISDUST
      REAL, INTENT(IN),  DIMENSION(ILGA) :: FLND   !< Fraction of land
      REAL, INTENT(IN),  DIMENSION(ILGA) :: GT     !< Surface temperature, \f$[K]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA) :: SMFR   !< Soil moisture fraction
      REAL, INTENT(IN),  DIMENSION(ILGA) :: FN     !< Fraction 
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ZSPD   !< Model surface horizontal wind speed \f$[m/sec]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA) :: USTARD !< Friction velocity \f$[m/sec]\f$
      REAL, INTENT(IN),  DIMENSION(ILGA) :: SUZ0   !< Aerodynamic roughness length for bare ground
      REAL, INTENT(IN),  DIMENSION(ILGA) :: SLAI   !< 
      REAL, INTENT(IN),  DIMENSION(ILGA) :: SPOT   !< Compositional fraction of preferential soil type 1 (paleo lake bed).
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST02   !< Compositional fraction of soil type 2 (medium)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST03   !< Compositional fraction of soil type 3 (fine)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST04   !< Compositional fraction of soil type 4 (coarse medium)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST06   !< Compositional fraction of soil type 6 (medium fine)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST13   !< Compositional fraction of soil type 13 (Asian taklimakan)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST14   !< Compositional fraction of soil type 14 (Asian loess)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST15   !< Compositional fraction of soil type 15 (Asian gobi)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST16   !< Compositional fraction of soil type 16 (Asian desert and sandland)
      REAL, INTENT(IN),  DIMENSION(ILGA) :: ST17   !< Compositional fraction of soil type 17 (Asian other mixture soil)
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PN0 !< First PLA size distribution parameter (\f$n_{0,i}\f$, amplitude)
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PHI0 !< Third PLA size distribution parameter (\f$\phi_{0,i}\f$, width)
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PSI !< Second PLA size distribution parameter (\f$\psi_{i}\f$, mode size)
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDUST*2) :: DIAGMAS !< Diagnostic calculation for model output of mass \f$[kg/m^2/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDUST*2) :: DIAGNUM !< Diagnostic calculation for model output of number \f$[1/m^2/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA) :: DEFA !< Emission flux of mineral dust mass for accumulation mode \f$[kg/m^2/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA) :: DEFC !< Emission flux of mineral dust mass for coarse mode) \f$[kg/m2/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA) :: FALL !< Fluxall array in mineral dust calculation
      REAL, INTENT(OUT), DIMENSION(ILGA) :: FA10 !< FA10 in mineral dust calculations
      REAL, INTENT(OUT), DIMENSION(ILGA) :: FA2  !< FA2 in mineral dust calculations
      REAL, INTENT(OUT), DIMENSION(ILGA) :: FA1  !< FA1 in mineral dust calculations 
      REAL, INTENT(OUT), DIMENSION(ILGA) :: DUWD !< Wind speed in mineral dust calculation \f$[m/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA) :: DUST !< Friction velocity in mineral dust calculation \f$[m/sec]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA) :: DUTH !< Friction velocity threshold in mineral dust calculation \f$[m/sec]\f$ 
      REAL, INTENT(OUT), DIMENSION(ILGA) :: USMK !< Time fraction of threshold exceedence in mineral dust calculation
!
      REAL, DIMENSION(NCLASS) :: UTH
      REAL, DIMENSION(NATS,NCLASS) :: SREL,SRELV,SU_SRELV
      REAL, DIMENSION(ILGA,ISEC) :: TDFLX,TDSIZE,TDVAR
      REAL, DIMENSION(ILGA) :: TDMASK
!
!
      INTEGER :: IL,IS
!-----------------------------------------------------------------------
!>     Dust emission from the surface
!
       CALL DUINIT1(UTH,SREL,SRELV,SU_SRELV,CUSCPLA)
!
       CALL DUFCC (FLND,GT,SMFR,FN,ZSPD,USTARD, &
                   SUZ0,SLAI,SPOT,ST02,ST03,ST04,ST06, &
                   ST13,ST14,ST15,ST16,ST17, &
                   UTH,SREL,SRELV,SU_SRELV, &
                   TDFLX,TDSIZE,TDVAR,TDMASK,ILGA,ISEC, &
                   ISVDUST,DEFA,DEFC, &
                   FALL,FA10,FA2,FA1, &
                   DUWD,DUST,DUTH,USMK, &
                   DIAGMAS,DIAGNUM,ISDUST)
!
!-----------------------------------------------------------------------
!>    Initialization of PLA parameters.
!
      PN0 =0.
      PHI0=YNA
      PSI =YNA
!
!>    Emission flux expressed in terms of PLA parameters for
!>    log-normal size distribution.
!
      DO IL=1,ILGA
        IF (TDMASK(IL)==1.) THEN
         DO IS=1,ISEC
          PN0 (IL,IS)=TDFLX(IL,IS)* &
                      1./(SQRT(2.*YPI)*LOG(TDVAR(IL,IS)))
          PHI0(IL,IS)=LOG(TDSIZE(IL,IS)/R0)
          PSI (IL,IS)=1./(2.*LOG(TDVAR(IL,IS))**2)
         ENDDO
        ENDIF
      ENDDO
!
      END SUBROUTINE DUSTP
