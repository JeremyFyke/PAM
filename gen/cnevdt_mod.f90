!>\file 
!>\brief Field declarations for tabulated growth data for CCN calculations. 
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      MODULE CNEVDT
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * JUN 20/2008 - K.VONSALZEN   TAKE OUT DATA TABLES AND READ IN
!                                   IN CNCONF INSTEAD
!     * AUG 10/2006 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      IMPLICIT NONE
!
!-----------------------------------------------------------------------
!     PRE-PROCESSED DATA FROM PROGRAM SCALED19 (DO NOT CHANGE!)
!     DATE (CCYYMMDD/HHMMSS.SSS) = 20081031/210808.211
!
      REAL, PARAMETER :: YNDEF = -.999990E+05
      INTEGER, PARAMETER :: IRD = 300
      REAL, DIMENSION(IRD) :: RAT,BSC
      INTEGER, PARAMETER :: IR1P =  50
      INTEGER, PARAMETER :: IB1P = 100
      REAL, TARGET, DIMENSION(IB1P,IRD) ::  BS1P
      REAL, TARGET, DIMENSION(IR1P,IB1P,IRD) ::  XP1P,TP1P
      INTEGER, PARAMETER :: IR2P =  49
      INTEGER, PARAMETER :: IB2P =  51
      REAL, TARGET, DIMENSION(IB2P,IRD) ::  BS2P
      REAL, TARGET, DIMENSION(IR2P,IB2P,IRD) ::  XP2P,TP2P
      INTEGER, PARAMETER :: IR3P =  46
      INTEGER, PARAMETER :: IB3P =  92
      REAL, TARGET, DIMENSION(IB3P,IRD) ::  BS3P
      REAL, TARGET, DIMENSION(IR3P,IB3P,IRD) ::  XP3P,TP3P
      INTEGER, PARAMETER :: IR1N =  50
      INTEGER, PARAMETER :: IB1N =   5
      REAL, TARGET, DIMENSION(IB1N,IRD) ::  BS1N
      REAL, TARGET, DIMENSION(IR1N,IB1N,IRD) ::  XP1N,TP1N
      INTEGER, PARAMETER :: IR2N =  49
      INTEGER, PARAMETER :: IB2N =   5
      REAL, TARGET, DIMENSION(IB2N,IRD) ::  BS2N
      REAL, TARGET, DIMENSION(IR2N,IB2N,IRD) ::  XP2N,TP2N
!-----------------------------------------------------------------------
      END MODULE CNEVDT
