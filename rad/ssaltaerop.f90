!>    \file
!>    \brief Calculation of optical properties for sea salt aerosol
!>           based on wet SSALT concentration, with log norm distribution 
!!    
!!    @authors K. von Salzen, J. Li, and X. Ma
!
!-----------------------------------------------------------------------	
      SUBROUTINE SSALTAEROP(EXTA, EXOMA, EXOMGA, FA, ABSA, EXTA055, &
                            EXTA086, SSA055, RHIN, ALOAD, RE, VE, &
                            IL1, IL2, ILG, LAY)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * FEB 07/2015 - K.VONSALZEN. Revised version for GCM18:
!     *                            - Expanded sizes for RHNODE,RENODE,
!     *                              VENODE,FR2NODE.
!     *                            - Changes to max/min bounds for
!     *                              VE and RH.
!     * 2012.4 - J.LI.   PLA VERSION BASED ON KNUT'S GROWTH METHOD,
!                        NO CRYSTALAZATION POINT.
!     * 2006.9 - LI & MA CONTINUOUS SIZE SCHEME
!-----------------------------------------------------------------------
!
      USE RDMOD
!
      IMPLICIT NONE
!
      REAL, DIMENSION(ILG,LAY,NBS):: EXTA   !< Extinction Coefficient * ALOAD
      REAL, DIMENSION(ILG,LAY,NBS):: EXOMA  !< EXTA Times Single Scattering Albedo
      REAL, DIMENSION(ILG,LAY,NBS):: EXOMGA !< EXOMA Times Asymmetry Factor
      REAL, DIMENSION(ILG,LAY,NBS):: FA     !< Square Of Asymmetry Factor
      REAL, DIMENSION(ILG,LAY,NBL):: ABSA   !< Absorption Coefficient * Albedo
      REAL, DIMENSION(ILG,LAY):: EXTA055    !< Extinction Coefficient At 0.55 um * ALOAD
      REAL, DIMENSION(ILG,LAY):: EXTA086    !< Extinction Coefficient At 0.865 um * ALOAD
      REAL, DIMENSION(ILG,LAY):: SSA055     !< Single Scattering Albedo At 0.55 um
      REAL, DIMENSION(ILG,LAY):: RHIN       !< Input relative humidity
      REAL, DIMENSION(ILG,LAY):: ALOAD      !< Sea Salt Aerosol Mass Ratio For Each Layer (Kg/Kg)
      REAL, DIMENSION(ILG,LAY):: RE         !< Effective Radius
      REAL, DIMENSION(ILG,LAY):: VE         !< Effective Variance
      INTEGER, INTENT(IN) :: ILG            !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LAY            !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: IL1, IL2
!
      REAL, DIMENSION(ILG,LAY) :: GA055, RH, FR1, FR2, SLOAD
      REAL, DIMENSION(NBS) :: SEXTA, SOMGA, SGA
      REAL, DIMENSION(NBL) :: SABSA
      REAL, DIMENSION(2) :: TH, TR, TV
      REAL ::  SEXT(6), SOMG(5), SG(5), SABS(9)
      REAL :: RHNODE(NHS), RENODE(NRS), VENODE(NVS)
!
      DATA RHNODE  /0.1, 0.5, 0.75, 0.85, 0.9, 0.93, 0.95, 0.96, 0.97, &
                    0.98, 0.99/
      DATA RENODE  /0.7, 1.7, 2.7, 3.7, 4.7, 5.7/
      DATA VENODE  /0.4, 0.6, 0.8/
!
!----------------------------------------------------------------------
!     Factor 10000, because the unit of specific extinction for aerosol
!     is m^2/gram, while for gas is cm^2/gram, in RADDRIV the same DP  
!     (air density * layer thickness) is used for both gas and aerosol.
!     ALOAD is dry loading in unit G(aerosol) / G(air).               
!----------------------------------------------------------------------
!
      DO 200 K = 1, LAY
      DO 200 I = IL1, IL2
        IF (ALOAD(I,K) .GT. 1.E-12)                                 THEN
!
        SLOAD(I,K)      =  10000. * ALOAD(I,K)
        RH(I,K)         =  MAX(MIN (RHIN(I,K), 0.95), 0.1)
        RE(I,K)         =  MAX(MIN (RE(I,K), 5.7), 0.7)
        VE(I,K)         =  MAX(MIN (VE(I,K), 0.8), 0.4)
!
        IH              =  MVIDX(RHNODE, NHS, RH(I,K))
        IR              =  MVIDX(RENODE, NRS, RE(I,K))
        IV              =  MVIDX(VENODE, NVS, VE(I,K))
!
        TH(2)           = (RH(I,K) - RHNODE(IH)) / &
                                             (RHNODE(IH+1) - RHNODE(IH))
        TH(1)           =  1.0 - TH(2)
        TR(2)           = (RE(I,K) - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)           =  1.0 - TR(2)
        TV(2)           = (VE(I,K) - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)           =  1.0 - TV(2)
!
        DO J = 1, NBS
          SEXTA(J)      =  0.0
          SOMGA(J)      =  0.0
          SGA(J)        =  0.0
        ENDDO
        SEXTA055        =  0.0
        SEXTA086        =  0.0
        SOMGA055        =  0.0
        SGA055          =  0.0
!
        DO J = 1, NBL
          SABSA(J)      =  0.0
        ENDDO
!
        DO 100 IHH      =  IH, IH + 1
        DO 100 IRR      =  IR, IR + 1
        DO 100 IVV      =  IV, IV + 1
!
          IREC          = (IHH - 1) * NRS * NVS + &
                          (IRR - 1) * NVS + IV
!
          SEXT=SEXTT2(IREC,:)
          SOMG=SOMGT2(IREC,:)
          SG=SGT2(IREC,:)
          SABS=SABST2(IREC,:)
!
          WTT           =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                           TV(IVV - IV + 1)
!
          DO J = 1, NBS
            SEXTA(J)    =  SEXTA(J) + SEXT(J) * WTT
            SOMGA(J)    =  SOMGA(J) + SOMG(J) * WTT
            SGA(J)      =  SGA(J) + SG(J) * WTT
          ENDDO
            SEXTA055    =  SEXTA055 + SEXT(5) * WTT
            SEXTA086    =  SEXTA086 + SEXT(6) * WTT
            SOMGA055    =  SOMGA055 + SOMG(5) * WTT
            SGA055      =  SGA055   + SG(5) * WTT
!
          DO J = 1, NBL
            SABSA(J)    =  SABSA(J) + SABS(J) * WTT
          ENDDO
!
  100   CONTINUE
!
!----------------------------------------------------------------------
!     The results of EXTA, EXOMA, EXOMGA, FA, ABSA are accumulated     
!     with DUST & SSALT calculated in other subroutines                
!----------------------------------------------------------------------
!
        DO J = 1, NBS
          EXTLOAD       =  SEXTA(J) * SLOAD(I,K)
          EXTA(I,K,J)   =  EXTA(I,K,J) + EXTLOAD
          EXTOMLOAD     =  EXTLOAD * SOMGA(J)
          EXOMA(I,K,J)  =  EXOMA(I,K,J) + EXTOMLOAD
          EXTOMGLOAD    =  EXTOMLOAD * SGA(J)
          EXOMGA(I,K,J) =  EXOMGA(I,K,J) + EXTOMGLOAD
          FA(I,K,J)     =  FA(I,K,J) + EXTOMGLOAD * SGA(J)
        ENDDO
          EXTA055(I,K)  =  SEXTA055
          SSA055(I,K)   =  SOMGA055
          GA055(I,K)    =  SGA055
          EXTA086(I,K)  =  SEXTA086
!
        DO J = 1, NBL
          ABSA(I,K,J)   =  ABSA(I,K,J) + SABSA(J) * SLOAD(I,K)
        ENDDO
!
        ELSE
          EXTA055(I,K)  =  0.0
          SSA055(I,K)   =  0.0
          GA055(I,K)    =  0.0
          EXTA086(I,K)  =  0.0
        ENDIF
  200 CONTINUE
!
      RETURN
      END SUBROUTINE SSALTAEROP
!
!>    \file
!!    \subsection ssec_details Details
!!    Variable details:
!!    | Name        | Details                                                  |
!!    |:------------|:---------------------------------------------------------|
!!    | EXTA        | EXTINCTION COEFFICIENT * ALOAD|  
!!    | EXOMA       | EXTA TIMES SINGLE SCATTERING ALBEDO|
!!    | EXOMGA      | EXOMA TIMES ASYMMETRY FACTOR|       
!!    | FA          | SQUARE OF ASYMMETRY FACTOR|
!!    | ABSA        | ABSORPTION COEFFICIENT * ALBEDO|
!!    | EXTA055     | EXTINCTION COEFFICIENT AT 0.55 UM * ALOAD|
!!    | EXTA086     | EXTINCTION COEFFICIENT AT 0.865 UM * ALOAD|
!!    | SSA055      | SINGLE SCATTERING ALBEDO AT 0.55 UM|
!!    | GA055       | ASYMMETRY FACTOR AT 0.55 UM|
!!    | RHIN        | INPUT RELATIVE HUMIDITY| 
!!    | ALOAD       | SEA SALT AEROSOL MASS RATIO FOR EACH LAYER (KG/KG)|
!!    | RE          | EFFECTIVE RADIUS|
!!    | RH          | RELATIVE HUMIDITY|
!!    | SEXT        | FIRST 4 ARE RESULTS FOR 4 SOLAR BANDS, THE FIFTH IS FOR 0.55 UM, THE LAST IS FOR 0.865 UM|
!!    | SOMG/SG     | FOR 4 ARE FOR 4 SOLAR BANDS, THE LAST FOR 0.55 UM|
!!    | SABS        | FIRST 9 ARE RESULTS FOR 9 LW BANDS|
