!>\file 
!>\brief Chemical parameters required for in-cloud oxidation of S(IV).
!        This subroutine provides Henry's law constant and reaction rates.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE EQUIP (ILG,ILEV,NEQP,ILEVI,IL1,IL2,ACHPA,ATEMP)
!
      IMPLICIT NONE
!
      REAL, DIMENSION(ILG,ILEV) :: ATEMP
      REAL, DIMENSION(ILG,ILEV,NEQP) :: ACHPA(ILG,ILEV,NEQP)
!
      REAL :: TEMP
      INTEGER :: ILG,ILEV,NEQP,ILEVI,IL1,IL2,L,IL
!-----------------------------------------------------------------------
!
      DO L=ILEVI,ILEV
      DO IL=IL1,IL2
        TEMP=ATEMP(IL,L)
!
        ACHPA(IL,L,1) = TEMP*1.0093E-01*                            &!PROC-DEPEND
                                EXP(3120.*(1./TEMP-1./298.))
        ACHPA(IL,L,2) = TEMP*1.7158E-03*                            &!PROC-DEPEND
                                EXP(5210.*(1./TEMP-1./298.))
        ACHPA(IL,L,3) = TEMP*1.0295E-10*                            &!PROC-DEPEND
                                EXP(6330.*(1./TEMP-1./298.))
        ACHPA(IL,L,4) = TEMP*2.5520E-03*                            &!PROC-DEPEND
                                EXP(2423.*(1./TEMP-1./298.))
        ACHPA(IL,L,5) = TEMP*1.0973E-09*                            &!PROC-DEPEND
                                EXP(1510.*(1./TEMP-1./298.))
        ACHPA(IL,L,6) = TEMP*7.9595E+03*                            &!PROC-DEPEND
                                EXP(6600.*(1./TEMP-1./298.))
        ACHPA(IL,L,7) = TEMP*9.4366E-04*                            &!PROC-DEPEND
                                EXP(2560.*(1./TEMP-1./298.))
        ACHPA(IL,L,8) = TEMP*206.032E+03*                           &!PROC-DEPEND
                                    EXP( 29.1657*(298./TEMP-1.) &
                                       + 16.8322*(1.+            &!PROC-DEPEND
                                        LOG(298./TEMP)-298./TEMP))
        ACHPA(IL,L,9) = TEMP*8.44851E+09*                           &!PROC-DEPEND
                                     EXP(34.8536*(298./TEMP-1.) &
                                         -5.3930*(1.+            &!PROC-DEPEND
                                        LOG(298./TEMP)-298./TEMP))
        ACHPA(IL,L,10) = TEMP*161.675E+03*                          &!PROC-DEPEND
                                     EXP(30.2355*(298./TEMP-1.) &
                                       + 19.9083*(1.+            &!PROC-DEPEND
                                        LOG(298./TEMP)-298./TEMP))
        ACHPA(IL,L,11) = 4.4E+11*                                   &!PROC-DEPEND
                                    EXP(-4131./TEMP)
        ACHPA(IL,L,12) = 2.6E+03*                                   &!PROC-DEPEND
                                    EXP(-966. /TEMP)
        ACHPA(IL,L,13) = 8.0E+04*                                   &!PROC-DEPEND
                               EXP(-3650.*(1./TEMP-1./298.))
      ENDDO
      ENDDO
!
      END SUBROUTINE EQUIP
