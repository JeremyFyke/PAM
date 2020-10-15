!>\file       
!>\brief  Dunne's parameterization of nucleation
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE DUNNEPAR(SCLNCL,ADU,CNH3N,CNH3CH,RKBN,RKBCH,RKTN,RKTCH, &
                          DUALFA,PRION,TA,RH,RHOA,H2SO4,NH3,YSCALE, &
                          YM3TOCM3,YSDUNNE,ILGA,LEVA)
!
      USE SDPARM, ONLY : AVO
      USE SDPHYS, ONLY : WA
      USE FPDEF,  ONLY : R8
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
      REAL(R8), DIMENSION(ILGA,LEVA) :: TEMP,AIRD,NH3P,H2SO4P
!
!-----------------------------------------------------------------------
!
      YM3TOCM3 = 1e6
      YSDUNNE  = 1e-6
!
!     Collection of parameters in nucleation parameterization.
!
      ADU = (/3.95451  , 9.702973, 12.62259,  -0.007066146, 182.4495 , 1.203451, &
             -4.188065 , 9.003471, 636801.6,   2.891024   , -11.48166, 25.49469, &
              0.1810722, 3.373738, 4.071246, -23.8002     ,  37.03029, 0.227413, &
              206.9792 , 3.138719 /)
      TEMP = dble(TA)/1000.d0
!
!     Calculate number density of air (molecules/cm3).
!
      AIRD = dble(RHOA)*dble(AVO)/dble(WA)/dble(YM3TOCM3)
!
!     Scale ammonia concentration to convert from volume mixing ratio
!     to 10e6*molecules/cm3
!
      NH3P = dble(NH3)*AIRD*dble(YSDUNNE)
!
!     Scale sulphuric acid concentration to convert from fmol/m3 
!     to 10e6*molecules/cm3
!
      H2SO4P = dble(H2SO4)*(dble(AVO)/(dble(YSCALE)*dble(YM3TOCM3)))*dble(YSDUNNE)
!
!     Calculate coefficients in Dunne's parameterization.
!
!       CNH3N=ADU(9) * (NH3P**(1-ADU(8))) / (1 + ADU(9) * (NH3P**(1-ADU(8)))*(H2SO4P**ADU(10)) )
!       CNH3N  = dble(ADU( 9)) * (NH3P**(1.d0-dble(ADU( 8)))) / (1.d0 + dble(ADU( 9)) * (NH3P**(1.d0-dble(ADU( 8))))*(H2SO4P**dble(ADU(10))) )
!       do i=1,ilga
!           do k=1,leva
!               print *,i,k,NH3P(i,k)
!               CNH3N(i,k)  = dble(ADU(9)) * (NH3P(i,k)**(1.d0-dble(ADU(8))))
!               print *,i,k,CNH3N(i,k)
!           enddo
!       enddo
      NH3P   = max(NH3P, 1d-20)
      CNH3N  = dble(ADU(9)) * (NH3P**(1.d0-dble(ADU(8))))
      CNH3N  = 1.d0 / CNH3N
      CNH3N  = 1.d0 / (CNH3N + (H2SO4P**dble(ADU(10))))

!     CNH3CH=ADU(19) * (NH3P**(1-ADU(15))) / (1 + ADU(19) * (NH3P**(1-ADU(15)))*(H2SO4P**ADU(20)) )
      CNH3CH = dble(ADU(19)) * (NH3P**(1.d0-dble(ADU(15)))) / (1.d0 + dble(ADU(19)) * &
               (NH3P**(1.d0-dble(ADU(15))))*(H2SO4P**dble(ADU(20))) )
      RKBN   =  DEXP(dble(ADU( 2)) - DEXP(dble(ADU( 3))*(TEMP-dble(ADU( 4)))))
      RKBCH  =  DEXP(dble(ADU(11)) - DEXP(dble(ADU(12))*(TEMP-dble(ADU(13)))))
      RKTN   = (DEXP(dble(ADU( 5)) - DEXP(dble(ADU( 6))*(TEMP-dble(ADU( 7)))))) * &
               dble(CNH3N ) * (NH3P / 100.d0)**dble(ADU(8)) * 100.d0**dble(ADU(8))
      RKTCH  = (DEXP(dble(ADU(16)) - DEXP(dble(ADU(17))*(TEMP-dble(ADU(18)))))) * &
               dble(CNH3CH) * (NH3P**dble(ADU(15)))
!
!     Calculate ion-ion recombination rate (Brasseur and Chattel).
!
      DUALFA=6.d-08*DSQRT(300.d0/dble(TA))+6.d-26*AIRD*(300.d0/dble(TA))**4.d0
!
!     Ion production rate (ion pairs/cm3/sec).
!
      PRION=5.d0
!
!     Get Nucleation rate scaling parameter to account for dependency
!     on relative humidity.
!
      SCLNCL = MAX((1.d0+1.5d0*(dble(RH)-0.38d0)+0.045d0*((dble(RH)-0.38d0)**3.d0)*(dble(TA)-208.d0)**2.d0), 0.d0)
!
!     * DEALLOCATE WORK ARRAYS.
!
      END SUBROUTINE DUNNEPAR
!> \file
!! \subsection ssec_details Details 
!! Ion-ion recombination rate is from Brasseur and Chattel \cite Brasseur1983
