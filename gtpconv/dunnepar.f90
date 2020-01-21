!>    \file       
!>
!>    \brief Purpose: Dunne's parameterization of nucleation
!>
!>    \author K. von Salzen
!>
!-----------------------------------------------------------------------
      SUBROUTINE DUNNEPAR(SCLNCL,ADU,CNH3N,CNH3CH,RKBN,RKBCH,RKTN,RKTCH, &
                          DUALFA,PRION,TA,RH,RHOA,H2SO4,NH3,YSCALE, &
                          YM3TOCM3,YSDUNNE,ILGA,LEVA)
!-----------------------------------------------------------------------
!
      USE SDPARM
      USE SDPHYS
      USE FPDEF
!
      IMPLICIT NONE
!
      REAL, INTENT(OUT), DIMENSION(20) :: ADU !< Nucleation parameters
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: CNH3N !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: CNH3CH !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: RKBN !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: RKBCH !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: RKTN !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: RKTCH !< Coefficient in Dunne's parameterization
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: DUALFA !< Ion-ion recombination rate (Brasseur and Chattel
                                                            !< \cite Brasseur1983)
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: PRION !< Ion production rate \f$[ion\:pairs/cm^3/sec]\f$)
      REAL(R8), INTENT(OUT), DIMENSION(ILGA,LEVA) :: SCLNCL !< Nucleation rate scaling parameter
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA) :: H2SO4 !< Sulphuric acid concentration
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: TA !< Air temperature \f$[K]\f$ 
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RH !< Relative humidity \f$[dimensionless]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: RHOA !< Air density \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: NH3 !< Ammonia concentration
      REAL, INTENT(IN) :: YSCALE !< Factor for conversion mol->fmol (1.e+15)
      REAL, INTENT(OUT) :: YM3TOCM3 !< Factor for conversion m3->cm3 (1.e+15) 
      REAL, INTENT(OUT) :: YSDUNNE !< Scaling factor (1.e-06)
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
!      
      REAL, DIMENSION(:,:), ALLOCATABLE :: TEMP,AIRD,NH3P,H2SO4P
!
!-----------------------------------------------------------------------
!
      YM3TOCM3=1.E+06
      YSDUNNE=1.E-06
!
!     * ALLOCATE WORK ARRAYS.
!
      ALLOCATE(TEMP(ILGA,LEVA))
      ALLOCATE(AIRD(ILGA,LEVA))
      ALLOCATE(NH3P(ILGA,LEVA))
      ALLOCATE(H2SO4P(ILGA,LEVA))
!
!>    Collection of parameters in nucleation parameterization.
!
      ADU = (/3.95451,9.702973,12.62259,-0.007066146,182.4495,1.203451, &
             -4.188065,9.003471,636801.6,2.891024,-11.48166,25.49469, &
              0.1810722,3.373738,4.071246,-23.8002,37.03029,0.227413, &
              206.9792,3.138719 /)
      TEMP=TA/1000.
!
!>    Calculate number density of air (molecules/cm3).
!
      AIRD=RHOA*AVO/WA/YM3TOCM3
!
!>    Scale ammonia concentration to convert from volume mixing ratio
!>    to 10e6*molecules/cm3
!
      NH3P=NH3*AIRD*YSDUNNE
!
!>    Scale sulphuric acid concentration to convert from fmol/m3 
!>    to 10e6*molecules/cm3
!
      H2SO4P=H2SO4*(AVO/(YSCALE*YM3TOCM3))*YSDUNNE
!
!>    Calculate coefficients in Dunne's parameterization.
!
      CNH3N=ADU(9) * (NH3P**(1-ADU(8))) &
               / (1 + ADU(9) * (NH3P**(1-ADU(8)))*(H2SO4P**ADU(10)) )
      CNH3CH=ADU(19) * (NH3P**(1-ADU(15))) &
               / (1 + ADU(19) * (NH3P**(1-ADU(15)))*(H2SO4P**ADU(20)) )
      RKBN=EXP(ADU(2) - EXP(ADU(3)*(TEMP-ADU(4))))
      RKBCH=EXP(ADU(11) - EXP(ADU(12)*(TEMP-ADU(13))))  
      RKTN=(EXP(ADU(5) - EXP(ADU(6)*(TEMP-ADU(7)))))*CNH3N* &
               (NH3P / 100.)**ADU(8) * 100**ADU(8)
      RKTCH=(EXP(ADU(16)-EXP(ADU(17)*(TEMP-ADU(18)))))*CNH3CH* &
            (NH3P**ADU(15))
!
!>    Calculate ion-ion recombination rate (Brasseur and Chattel
!>    \cite Brasseur1983).
!
      DUALFA=6.E-08*SQRT(300./TA)+6.E-26*AIRD*(300./TA)**4.
!
!>    Ion production rate (ion pairs/cm3/sec).
!
      PRION=5.
!
!>    Get Nucleation rate scaling parameter to account for dependency
!>    on relative humidity.
!
      SCLNCL=(1.+1.5*(RH-0.38)+0.045*((RH-0.38)**3)*(TA-208.)**2)
      SCLNCL=MAX(SCLNCL,0.)
!
!     * DEALLOCATE WORK ARRAYS.
!
      DEALLOCATE(TEMP)
      DEALLOCATE(AIRD)
      DEALLOCATE(NH3P)
      DEALLOCATE(H2SO4P)
!
      END SUBROUTINE DUNNEPAR
