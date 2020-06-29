!>    \file
!>    \brief Internal mixing of sulfate (NH4)2SO4, BC and OC and also considers
!>    partial internal mixing effect. Applied to bulk and PLA. New BC refractive 
!>    index (following Bond) is used.
!!
!!    @authors J. Li and K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE AEROMX3OP (EXTA, EXOMA, EXOMGA, FA, ABSA, TAUA055, &
                            ABSA055, TAUA086, RHIN, SO4LOAD, BCOLOAD, &
                            BCYLOAD, OCOLOAD, OCYLOAD, REAM3, VEAM3, &
                            RESO4, VESO4, REBCY, VEBCY, REOCY, VEOCY, &
                            REBCO, VEBCO, REOCO, VEOCO, &
                            IL1, IL2, ILG, LAY)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     JULY. 2017, J. LI & K.VON SALZEN
!----------------------------------------------------------------------
!
      IMPLICIT NONE
!
      REAL, DIMENSION(ILG,LAY,NBS):: EXTA    !< Extinction coefficient
      REAL, DIMENSION(ILG,LAY,NBS):: EXOMA   !< Extinction coefficient times single scattering albedo
      REAL, DIMENSION(ILG,LAY,NBS):: EXOMGA  !< Exoma times asymmetry factor
      REAL, DIMENSION(ILG,LAY,NBS):: FA      !< Square of asymmetry factor 
      REAL, DIMENSION(ILG,LAY,NBL):: ABSA    !< Absorption coefficient with DP factor
      REAL, DIMENSION(ILG,LAY):: RHIN        !< Input relative humidity
      REAL, DIMENSION(ILG,LAY):: SO4LOAD     !< SO4 load
      REAL, DIMENSION(ILG,LAY):: BCOLOAD     !< Hydrophobic BC load
      REAL, DIMENSION(ILG,LAY):: BCYLOAD     !< Hydrophilic BC load
      REAL, DIMENSION(ILG,LAY):: OCOLOAD     !< Hydrophobic OC load
      REAL, DIMENSION(ILG,LAY):: OCYLOAD     !< Hydrophilic OC load
      REAL, DIMENSION(ILG,LAY):: REAM3       !< Effective radius for the mixed three
      REAL, DIMENSION(ILG,LAY):: VEAM3       !< Effective variance for the mixed three 
      REAL, DIMENSION(ILG,LAY):: RESO4       !< Effective radius for SO4
      REAL, DIMENSION(ILG,LAY):: VESO4       !< Effective variance for SO4
      REAL, DIMENSION(ILG,LAY):: REBCY       !< Effective radius for hydrophilic BC
      REAL, DIMENSION(ILG,LAY):: VEBCY       !< Effective variance for hydrophilic BC
      REAL, DIMENSION(ILG,LAY):: REOCY       !< Effective radius for hydrophilic OC
      REAL, DIMENSION(ILG,LAY):: VEOCY       !< Effective variance for hydrophilic OC
      REAL, DIMENSION(ILG,LAY):: REBCO       !< Effective radius for hydrophobic BC
      REAL, DIMENSION(ILG,LAY):: VEBCO       !< Effective variance for hydrophobic BC
      REAL, DIMENSION(ILG,LAY):: REOCO       !< Effective radius for hydrophobic OC
      REAL, DIMENSION(ILG,LAY):: VEOCO       !< Effective variance for hydrophobic OC
      REAL, DIMENSION(ILG,LAY,4):: TAUA055   !< Optical depth at 0.55 um
      REAL, DIMENSION(ILG,LAY,4):: ABSA055   !< Absorption coefficient with dp factor at 0.55 um
      REAL, DIMENSION(ILG,LAY,4):: TAUA086   !< Optical depth at 0.86 um
!     
!     INTERNAL WORK VARIABLES 
!
      PARAMETER (NBS = 4, NBL = 9, NH = 6, NR = 4, NV = 3, NF1 = 6, NF2 = 6)
      REAL, DIMENSION(NBS,6):: SOMGA, SEXTA, SGA         
      REAL ::  RHNODE(NH), RENODE(NR), VENODE(NV), FR1NODE(NF1), &
               FR2NODE(NF2), SEXT(6), SOMG(5), SG(5), LABS(9), SEXTA055(6), &
               SABSA055(6), SEXTA086(6), LABSA(NBL,6), SS(17)
      REAL, DIMENSION(2):: TH, TR, TV, TF1, TF2
      REAL :: REA1
!
      DATA RHNODE  /0.1, 0.6, 0.8, 0.9, 0.94, 0.98/
      DATA RENODE  /0.06, 0.14, 0.22, 0.3/
      DATA VENODE  /0.6, 1.5, 2.4/
      DATA FR1NODE /1.0, 0.8, 0.6, 0.4, 0.2, 0.0/
      DATA FR2NODE /0.0, 0.05, 0.1, 0.3, 0.7, 1.0/
!
      COMMON /AMIX3OPT/AEROMX3S(17,2592), AEROMX3L(9,2592)
!
!     Factor 10000, because the unit of specific extinction for aerosol
!     is m^2/gram, while for gas is cm^2/gram, in RADDRIV the same DP  
!     (air density * layer thickness) is used for both gas and aerosol.
!     ALOAD is dry loading in unit G(AEROSOL) / G(AIR).               
!
      YTINY = 10. * TINY(REA1)
!
!     FRACSO4, FRACBCY, FRACOCY determine how many percent (NH)4SO4,
!     BCY, OCY join the mixing, as SO4M, BCYM, OCYM, and how many are
!     internal mixing, as SO4N, BCYN, OCYN
!
      FRACSO4  = 1.
      FRACBCY  = 1.
      FRACOCY  = 1.
      DO 200 K = 1, LAY
      DO 200 I = IL1, IL2
        RH               =  MAX(MIN (RHIN(I,K), 0.98), 0.1)
        SO4M             =  10000. * SO4LOAD(I,K) * FRACSO4
        SO4N             =  10000. * SO4LOAD(I,K) * (1.0 - FRACSO4)
        BCO              =  10000. * BCOLOAD(I,K)
        BCYM             =  10000. * BCYLOAD(I,K) * FRACBCY
        BCYN             =  10000. * BCYLOAD(I,K) * (1.0 - FRACBCY)
        OCO              =  10000. * OCOLOAD(I,K)
        OCYM             =  10000. * OCYLOAD(I,K) * FRACOCY
        OCYN             =  10000. * OCYLOAD(I,K) * (1.0 - FRACOCY)
!
        SEXTA(:,:)       =  0.0
        SOMGA(:,:)       =  0.0
        SGA(:,:)         =  0.0
        SEXTA055(:)      =  0.0
        SABSA055(:)      =  0.0
        SEXTA086(:)      =  0.0
        LABSA(:,:)       =  0.0
!
        SBO              =  SO4M + BCYM + OCYM
        TOT              =  SBO + SO4N + BCYN  + OCYN + BCO  + OCO
        IF (TOT .GT. 5.E-09)                                        THEN
!
        RE               =  MAX(MIN (REAM3(I,K), 0.3), 0.06)
        VE               =  MAX(MIN (VEAM3(I,K), 2.4), 0.6)
!
        IH               =  MVIDX(RHNODE, NH, RH)
        IR               =  MVIDX(RENODE, NR, RE)
        IV               =  MVIDX(VENODE, NV, VE)
        TH(2)            = (RH - RHNODE(IH)) / &
                                             (RHNODE(IH+1) - RHNODE(IH))
        TH(1)            =  1.0 - TH(2)
        TR(2)            = (RE - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)            =  1.0 - TR(2)
        TV(2)            = (VE - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)            =  1.0 - TV(2)
!
        IF (SBO .GT. YTINY)                                         THEN
          FR1            =  MAX(MIN (SO4M / SBO, 1.0), 0.0)
          FR2            =  MAX(MIN (BCYM / SBO, 1.0), 0.0)
        ELSE
          FR1            =  0.0
          FR2            =  0.0
        ENDIF
        IF1              =  MVIDX(FR1NODE, NF1, FR1)
        IF2              =  MVIDX(FR2NODE, NF2, FR2)
!
        TF1(2)           = (FR1 - FR1NODE(IF1)) / &
                                         (FR1NODE(IF1+1) - FR1NODE(IF1))
        TF1(1)           =  1.0 - TF1(2)
        TF2(2)           = (FR2 - FR2NODE(IF2)) / &
                                         (FR2NODE(IF2+1) - FR2NODE(IF2))
        TF2(1)           =  1.0 - TF2(2)
!
        DO 101 IHH       =  IH, IH + 1
        DO 101 IRR       =  IR, IR + 1
        DO 101 IVV       =  IV, IV + 1
        DO 101 IFF1      =  IF1, IF1 + 1
        DO 101 IFF2      =  IF2, IF2 + 1
!
          IREC           = (IHH - 1) * NR * NV * NF1 * NF2 + &
                           (IRR - 1) * NV * NF1 * NF2 + &
                           (IVV - 1) * NF1 * NF2 + &
                           (IFF1 - 1) * NF2 + IFF2
!
          SS(1:17)       =  AEROMX3S(1:17,IREC)
          SEXT(1:6)      =  SS(2:7)
          SOMG(1:5)      =  SS(8:12)
          SG(1:5)        =  SS(13:17)
          LABS(1:9)      =  AEROMX3L(1:9,IREC)
!
          WTT            =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                            TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) * &
                            TF2(IFF2 - IF2 + 1)
          DO J  = 1, NBS
            SEXTA(J,1)   =  SEXTA(J,1) + SEXT(J) * SS(1) * WTT
            SOMGA(J,1)   =  SOMGA(J,1) + SOMG(J) * WTT
            SGA(J,1)     =  SGA(J,1) + SG(J) * WTT
          ENDDO
            FACT         =  SEXT(5) * SS(1) * WTT
            SEXTA055(1)  =  SEXTA055(1) + FACT
            SABSA055(1)  =  SABSA055(1) + FACT * (1.0 - SOMG(5))
            SEXTA086(1)  =  SEXTA086(1) + SEXT(6) * SS(1) * WTT
            LABSA(1:9,1) =  LABSA(1:9,1) + LABS(1:9) * SS(1) * WTT
  101   CONTINUE
!
!      Pure sulfate, the external mixing part, hydroscopic
!
        IF (SO4M .GT. 1.E-10 .OR. SO4N .GT. 1.E-10)                 THEN
        RE               =  MAX(MIN (RESO4(I,K), 0.3), 0.06)
        VE               =  MAX(MIN (VESO4(I,K), 2.4), 0.6)
!
        IR               =  MVIDX(RENODE, NR, RE)
        IV               =  MVIDX(VENODE, NV, VE)
        TR(2)            = (RE - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)            =  1.0 - TR(2)
        TV(2)            = (VE - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)            =  1.0 - TV(2)
!
        TF1(1)           =  1.0
        TF1(2)           =  0.0
        TF2(1)           =  1.0
        TF2(2)           =  0.0
        IF1              =  1
        IF2              =  1
!
        DO 102 IHH       =  IH, IH + 1
        DO 102 IRR       =  IR, IR + 1
        DO 102 IVV       =  IV, IV + 1
        DO 102 IFF1      =  IF1, IF1 + 1
        DO 102 IFF2      =  IF2, IF2 + 1
!
          IREC           = (IHH - 1) * NR * NV * NF1 * NF2 + &
                           (IRR - 1) * NV * NF1 * NF2 + &
                           (IVV - 1) * NF1 * NF2 + &
                           (IFF1 - 1) * NF2 + IFF2
!
          SS(1:17)       =  AEROMX3S(1:17,IREC)
          SEXT(1:6)      =  SS(2:7)
          SOMG(1:5)      =  SS(8:12)
          SG(1:5)        =  SS(13:17)
          LABS(1:9)      =  AEROMX3L(1:9,IREC)
!
          WTT            =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                            TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) * &
                            TF2(IFF2 - IF2 + 1)
          DO J  = 1, NBS
            SEXTA(J,2)   =  SEXTA(J,2) + SEXT(J) * SS(1) * WTT
            SOMGA(J,2)   =  SOMGA(J,2) + SOMG(J) * WTT
            SGA(J,2)     =  SGA(J,2) + SG(J) * WTT
          ENDDO
            FACT         =  SEXT(5) * SS(1) * WTT
            SEXTA055(2)  =  SEXTA055(2) + FACT
            SABSA055(2)  =  SABSA055(2) + FACT * (1.0 - SOMG(5))
            SEXTA086(2)  =  SEXTA086(2) + SEXT(6) * SS(1) * WTT
            LABSA(1:9,2) =  LABSA(1:9,2) + LABS(1:9) * SS(1) * WTT
  102   CONTINUE
        ENDIF
!
!      Pure  BCY external mixing, hydroscopic
!
        IF (BCYM .GT. 1.E-10 .OR. BCYN .GT. 1.E-10)                 THEN
        RE               =  MAX(MIN (REBCY(I,K), 0.3), 0.06)
        VE               =  MAX(MIN (VEBCY(I,K), 2.4), 0.6)
        IR               =  MVIDX(RENODE, NR, RE)
        IV               =  MVIDX(VENODE, NV, VE)
        TR(2)            = (RE - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)            =  1.0 - TR(2)
        TV(2)            = (VE - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)            =  1.0 - TV(2)
        TF1(1)           =  0.0
        TF1(2)           =  1.0
        TF2(1)           =  0.0
        TF2(2)           =  1.0
        IF1              =  5
        IF2              =  5
!
        DO 103 IHH       =  IH, IH + 1
        DO 103 IRR       =  IR, IR + 1
        DO 103 IVV       =  IV, IV + 1
        DO 103 IFF1      =  IF1, IF1 + 1
        DO 103 IFF2      =  IF2, IF2 + 1
!
          IREC           = (IHH - 1) * NR * NV * NF1 * NF2 + &
                           (IRR - 1) * NV * NF1 * NF2 + &
                           (IVV - 1) * NF1 * NF2 + &
                           (IFF1 - 1) * NF2 + IFF2
!
          SS(1:17)       =  AEROMX3S(1:17,IREC)
          SEXT(1:6)      =  SS(2:7)
          SOMG(1:5)      =  SS(8:12)
          SG(1:5)        =  SS(13:17)
          LABS(1:9)      =  AEROMX3L(1:9,IREC)
!
          WTT            =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                            TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) * &
                            TF2(IFF2 - IF2 + 1)
          DO J  = 1, NBS
            SEXTA(J,3)   =  SEXTA(J,3) + SEXT(J) * SS(1) * WTT
            SOMGA(J,3)   =  SOMGA(J,3) + SOMG(J) * WTT
            SGA(J,3)     =  SGA(J,3) + SG(J) * WTT
           ENDDO
            FACT         =  SEXT(5) * SS(1) * WTT
            SEXTA055(3)  =  SEXTA055(3) + FACT
            SABSA055(3)  =  SABSA055(3) + FACT * (1.0 - SOMG(5))
            SEXTA086(3)  =  SEXTA086(3) + SEXT(6) * SS(1) * WTT
            LABSA(1:9,3) =  LABSA(1:9,3) + LABS(1:9) * SS(1) * WTT
  103   CONTINUE
        ENDIF
!
!      Pure  BCO external mixing, non-hydroscpic
!
        IF (BCO .GT. 1.E-10)                                        THEN
        RE               =  MAX(MIN (REBCO(I,K), 0.3), 0.06)
        VE               =  MAX(MIN (VEBCO(I,K), 2.4), 0.6)
        IR               =  MVIDX(RENODE, NR, RE)
        IV               =  MVIDX(VENODE, NV, VE)
        TR(2)            = (RE - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)            =  1.0 - TR(2)
        TV(2)            = (VE - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)            =  1.0 - TV(2)
        TH(1)            =  1.0
        TH(2)            =  0.0
        IH               =  1
        TF1(1)           =  0.0
        TF1(2)           =  1.0
        TF2(1)           =  0.0
        TF2(2)           =  1.0
        IF1              =  5
        IF2              =  5
!
        DO 104 IHH       =  IH, IH + 1
        DO 104 IRR       =  IR, IR + 1
        DO 104 IVV       =  IV, IV + 1
        DO 104 IFF1      =  IF1, IF1 + 1
        DO 104 IFF2      =  IF2, IF2 + 1
!
          IREC           = (IHH - 1) * NR * NV * NF1 * NF2 + &
                           (IRR - 1) * NV * NF1 * NF2 + &
                           (IVV - 1) * NF1 * NF2 + &
                           (IFF1 - 1) * NF2 + IFF2
!
          SS(1:17)       =  AEROMX3S(1:17,IREC)
          SEXT(1:6)      =  SS(2:7)
          SOMG(1:5)      =  SS(8:12)
          SG(1:5)        =  SS(13:17)
          LABS(1:9)      =  AEROMX3L(1:9,IREC)
!
          WTT            =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                            TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) * &
                            TF2(IFF2 - IF2 + 1)
          DO J  = 1, NBS
            SEXTA(J,4)   =  SEXTA(J,4) + SEXT(J) * SS(1) * WTT
            SOMGA(J,4)   =  SOMGA(J,4) + SOMG(J) * WTT
            SGA(J,4)     =  SGA(J,4) + SG(J) * WTT
           ENDDO
            FACT         =  SEXT(5) * SS(1) * WTT
            SEXTA055(4)  =  SEXTA055(4) + FACT
            SABSA055(4)  =  SABSA055(4) + FACT * (1.0 - SOMG(5))
            SEXTA086(4)  =  SEXTA086(4) + SEXT(6) * SS(1) * WTT
            LABSA(1:9,4) =  LABSA(1:9,4) + LABS(1:9) * SS(1) * WTT
  104   CONTINUE
        ENDIF
!
!      Pure  OCY external mixing, hydroscpic
!
        IF (OCYM .GT. 1.E-10 .OR. OCYN .GT. 1.E-10)                 THEN
        RE               =  MAX(MIN (REOCY(I,K), 0.3), 0.06)
        VE               =  MAX(MIN (VEOCY(I,K), 2.4), 0.6)
        IH               =  MVIDX(RHNODE, NH, RH)
        IR               =  MVIDX(RENODE, NR, RE)
        IV               =  MVIDX(VENODE, NV, VE)
        TH(2)            = (RH - RHNODE(IH)) / &
                                             (RHNODE(IH+1) - RHNODE(IH))
        TH(1)            =  1.0 - TH(2)
        TR(2)            = (RE - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)            =  1.0 - TR(2)
        TV(2)            = (VE - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)            =  1.0 - TV(2)
        TF1(1)           =  0.0
        TF1(2)           =  1.0
        TF2(1)           =  1.0
        TF2(2)           =  0.0
        IF1              =  5
        IF2              =  1
!
        DO 105 IHH       =  IH, IH + 1
        DO 105 IRR       =  IR, IR + 1
        DO 105 IVV       =  IV, IV + 1
        DO 105 IFF1      =  IF1, IF1 + 1
        DO 105 IFF2      =  IF2, IF2 + 1
!
          IREC           = (IHH - 1) * NR * NV * NF1 * NF2 + &
                           (IRR - 1) * NV * NF1 * NF2 + &
                           (IVV - 1) * NF1 * NF2 + &
                           (IFF1 - 1) * NF2 + IFF2
!
          SS(1:17)       =  AEROMX3S(1:17,IREC)
          SEXT(1:6)      =  SS(2:7)
          SOMG(1:5)      =  SS(8:12)
          SG(1:5)        =  SS(13:17)
          LABS(1:9)      =  AEROMX3L(1:9,IREC)
!
          WTT            =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                            TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) * &
                            TF2(IFF2 - IF2 + 1)
!
          DO J  = 1, NBS
            SEXTA(J,5)   =  SEXTA(J,5) + SEXT(J) * SS(1) * WTT
            SOMGA(J,5)   =  SOMGA(J,5) + SOMG(J) * WTT
            SGA(J,5)     =  SGA(J,5) + SG(J) * WTT
          ENDDO
            FACT         =  SEXT(5) * SS(1) * WTT
            SEXTA055(5)  =  SEXTA055(5) + FACT
            SABSA055(5)  =  SABSA055(5) + FACT * (1.0 - SOMG(5))
            SEXTA086(5)  =  SEXTA086(5) + SEXT(6) * SS(1) * WTT
            LABSA(1:9,5) =  LABSA(1:9,5) + LABS(1:9) * SS(1) * WTT
  105   CONTINUE
        ENDIF
!
!      Pure  OCO external mixing, non-hydroscpic
!
        IF (OCO .GT. 1.E-10)                                        THEN
        RE               =  MAX(MIN (REOCY(I,K), 0.3), 0.06)
        VE               =  MAX(MIN (VEOCY(I,K), 2.4), 0.6)
        IR               =  MVIDX(RENODE, NR, RE)
        IV               =  MVIDX(VENODE, NV, VE)
        TR(2)            = (RE - RENODE(IR)) / &
                                             (RENODE(IR+1) - RENODE(IR))
        TR(1)            =  1.0 - TR(2)
        TV(2)            = (VE - VENODE(IV)) / &
                                             (VENODE(IV+1) - VENODE(IV))
        TV(1)            =  1.0 - TV(2)
        TH(1)            =  1.0
        TH(2)            =  0.0
        IH               =  1
        TF1(1)           =  0.0
        TF1(2)           =  1.0
        TF2(1)           =  1.0
        TF2(2)           =  0.0
        IF1              =  5
        IF2              =  1
!
        DO 106 IHH       =  IH, IH + 1
        DO 106 IRR       =  IR, IR + 1
        DO 106 IVV       =  IV, IV + 1
        DO 106 IFF1      =  IF1, IF1 + 1
        DO 106 IFF2      =  IF2, IF2 + 1
!
          IREC           = (IHH - 1) * NR * NV * NF1 * NF2 + &
                           (IRR - 1) * NV * NF1 * NF2 + &
                           (IVV - 1) * NF1 * NF2 + &
                           (IFF1 - 1) * NF2 + IFF2
!
          SS(1:17)       =  AEROMX3S(1:17,IREC)
          SEXT(1:6)      =  SS(2:7)
          SOMG(1:5)      =  SS(8:12)
          SG(1:5)        =  SS(13:17)
          LABS(1:9)      =  AEROMX3L(1:9,IREC)
!
          WTT            =  TH(IHH - IH + 1) * TR(IRR - IR + 1) * &
                            TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) * &
                            TF2(IFF2 - IF2 + 1)
!
          DO J  = 1, NBS
            SEXTA(J,6)   =  SEXTA(J,6) + SEXT(J) * SS(1) * WTT
            SOMGA(J,6)   =  SOMGA(J,6) + SOMG(J) * WTT
            SGA(J,6)     =  SGA(J,6) + SG(J) * WTT
          ENDDO
            FACT         =  SEXT(5) * SS(1) * WTT
            SEXTA055(6)  =  SEXTA055(6) + FACT
            SABSA055(6)  =  SABSA055(6) + FACT * (1.0 - SOMG(5))
            SEXTA086(6)  =  SEXTA086(6) + SEXT(6) * SS(1) * WTT
            LABSA(1:9,6) =  LABSA(1:9,6) + LABS(1:9) * SS(1) * WTT
  106   CONTINUE
        ENDIF
!
!----------------------------------------------------------------------
!    The results of EXTA, EXOMA, EXOMGA, FA, ABSA are accumulated     
!    with DUST & SSALT calculated in other subroutines                
!----------------------------------------------------------------------
!
        DO J  = 1, NBS
          EXT1           =  SEXTA(J,1) * SBO
          EXT2           =  SEXTA(J,2) * SO4N
          EXT3           =  SEXTA(J,3) * BCYN
          EXT4           =  SEXTA(J,4) * BCO
          EXT5           =  SEXTA(J,5) * OCYN
          EXT6           =  SEXTA(J,6) * OCO
          EXTA(I,K,J)    =  EXTA(I,K,J) + EXT1 + EXT2 + EXT3 + &
                                          EXT4 + EXT5 + EXT6
          EXTOM1         =  EXT1 * SOMGA(J,1)
          EXTOM2         =  EXT2 * SOMGA(J,2)
          EXTOM3         =  EXT3 * SOMGA(J,3)
          EXTOM4         =  EXT4 * SOMGA(J,4)
          EXTOM5         =  EXT5 * SOMGA(J,5)
          EXTOM6         =  EXT6 * SOMGA(J,6)
          EXOMA(I,K,J)   =  EXOMA(I,K,J) + EXTOM1 + EXTOM2 + EXTOM3 + &
                                           EXTOM4 + EXTOM5 + EXTOM6
          EXTOMG1        =  EXTOM1 * SGA(J,1)
          EXTOMG2        =  EXTOM2 * SGA(J,2)
          EXTOMG3        =  EXTOM3 * SGA(J,3)
          EXTOMG4        =  EXTOM4 * SGA(J,4)
          EXTOMG5        =  EXTOM5 * SGA(J,5)
          EXTOMG6        =  EXTOM6 * SGA(J,6)
          EXOMGA(I,K,J)  =  EXOMGA(I,K,J) + EXTOMG1 + EXTOMG2 + &
                                  EXTOMG3 + EXTOMG4 + EXTOMG5 + EXTOMG6
!
          FA(I,K,J)      =  FA(I,K,J) + EXTOMG1 * SGA(J,1) + &
                                        EXTOMG2 * SGA(J,2) + &
                                        EXTOMG3 * SGA(J,3) + &
                                        EXTOMG4 * SGA(J,4) + &
                                        EXTOMG5 * SGA(J,5) + &
                                        EXTOMG6 * SGA(J,6)
        ENDDO
!
!----------------------------------------------------------------------
!     4: The total mixed three; 1: sulfate; 2: BC; 3: OC               
!----------------------------------------------------------------------
!
          XM             =  SEXTA055(1) * SBO
          XS             =  SEXTA055(2) * SO4M
          XB             =  SEXTA055(3) * BCYM
          XO             =  SEXTA055(5) * OCYM
          TAUA055(I,K,1) =  SEXTA055(2) * SO4N + (XM - XB - XO)
          TAUA055(I,K,2) =  SEXTA055(3) * BCYN + SEXTA055(4) * BCO + &
                           (XM - XS - XO)
          TAUA055(I,K,3) =  SEXTA055(5) * OCYN + SEXTA055(6) * OCO + &
                           (XM - XS - XB)
          TAUA055(I,K,4) =  TAUA055(I,K,1) + TAUA055(I,K,2) + &
                            TAUA055(I,K,3)
!
          XM             =  SABSA055(1) * SBO
          XS             =  SABSA055(2) * SO4M
          XB             =  SABSA055(3) * BCYM
          XO             =  SABSA055(5) * OCYM
          ABSA055(I,K,1) =  SABSA055(2) * SO4N + (XM - XB - XO)
          ABSA055(I,K,2) =  SABSA055(3) * BCYN + SABSA055(4) * BCO + &
                           (XM - XS - XO)
          ABSA055(I,K,3) =  SABSA055(5) * OCYN + SABSA055(6) * OCO + &
                           (XM - XS - XB)
          ABSA055(I,K,4) =  ABSA055(I,K,1) + ABSA055(I,K,2) + &
                            ABSA055(I,K,3)
!
          XM             =  SEXTA086(1) * SBO
          XS             =  SEXTA086(2) * SO4M
          XB             =  SEXTA086(3) * BCYM
          XO             =  SEXTA086(5) * OCYM
          TAUA086(I,K,1) =  SEXTA086(2) * SO4N + (XM - XB - XO)
          TAUA086(I,K,2) =  SEXTA086(3) * BCYN + SEXTA086(4) * BCO + &
                           (XM - XS - XO)
          TAUA086(I,K,3) =  SEXTA086(5) * OCYN + SEXTA086(6) * OCO + &
                           (XM - XS - XB)
          TAUA086(I,K,4) =  TAUA086(I,K,1) + TAUA086(I,K,2) + &
                            TAUA086(I,K,3)
!
        DO J  = 1, NBL
          ABSA(I,K,J)    =  ABSA(I,K,J) + LABSA(J,1) * SBO + &
                            LABSA(J,2) * SO4N + LABSA(J,3) * BCYN + &
                            LABSA(J,4) * BCO  + LABSA(J,5) * OCYN + &
                            LABSA(J,6) * OCO
        ENDDO
!
        ELSE
          TAUA055(I,K,:) =  0.0
          ABSA055(I,K,:) =  0.0
          TAUA086(I,K,:) =  0.0
        ENDIF
  200 CONTINUE
      RETURN
      END SUBROUTINE AEROMX3OP
!
!> \file
!! \subsection ssec_details Details
!!    Variable details:    
!!    | Name        | Details                                                  |
!!    |:------------|:---------------------------------------------------------|
!!    | EXTA        | EXTINCTION COEFFICIENT|
!!    | EXOMA       | EXTINCTION COEFFICIENT TIMES SINGLE SCATTERING ALBEDO|
!!    | EXOMGA      | EXOMA TIMES ASYMMETRY FACTOR|
!!    | FA          | SQUARE OF ASYMMETRY FACTOR|
!!    | TAUA055     | OPTICAL DEPTH AT 0.55 UM, 4: TOTAL OF THREE AS MIXING + HYDROPHOBIC, 1, 2, 3: PURE SULFATE, BC, OC|
!!    | TAUA086     | OPTICAL DEPTH AT 0.86 UM, 4: TOTAL OF THREE AS MIXING + HYDROPHOBIC, 1, 2, 3: PURE SULFATE, BC, OC|
!!    | ABSA        | ABSORPTION COEFFICIENT WITH DP FACTOR|
!!    | RHIN        | INPUT RELATIVE HUMIDITY|
!!    | SO4LOAD     | SO4 LOAD|
!!    | BCOLOAD     | HYDROPHOBIC BC LOAD|
!!    | BCYLOAD     | HYDROPHYLIC BC LOAD|
!!    | OCOLOAD     | HYDROPHOBIC OC LOAD|
!!    | OCYLOAD     | HYDROPHYLIC OC LOAD|
!!    | RE          | EFFECTIVE RADIUS, LIKE RESO4 IS THE EFFECTIVE R FOR SO4|
!!    | VE          | EFFECTIVE VARIANCE|
!!    | REAM3/VEAM3 | EFFECTIVE RADIUS FOR THE MIXED THREE|
!!    | RH          | RELATIVE HUMIDITY|
!!    | SEXT        | AEROMX3S(1:17,IREC), 1 THE GROWTH FACTOR, 2-5 EXT FOR 4 SOLAR BANDS, 6-7 FOR 0.55 AND 0.86 UM, 8-11 SINGLE SCATT ALBEDO FOR 4 BANDS, 12 FOR 0.55 UM, 13-16 G FOR 4 BANDS 17 G FOR 0.55 UM|
!!    | LABS        | FIRST 9 ARE RESULTS FOR 9 LW BANDS|
