!>    \file
!>
!>    \brief Arrays for model input/output of aerosol size distribution
!            properties (i.e. shape and concentration).
!>
!>    \author K. von Salzen
!      
!-----------------------------------------------------------------------

      MODULE SDI
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * AUG 11/2006 - K.VONSALZEN   NEW.
!-----------------------------------------------------------------------
!
      IMPLICIT NONE
!
      INTEGER, PARAMETER :: ISMAX=20      !< Maximum number of sections
      INTEGER, PARAMETER :: KMAX=4        !< Maximum number of aerosol types
      INTEGER, PARAMETER :: NMAX=100000   !< Maximum number of separate input size distributions
      REAL, PARAMETER :: YNAI=-9999.
!
      TYPE TEXTTIO
        INTEGER :: ISEC
        REAL, DIMENSION(ISMAX) :: PN0,PPHI0,PPSI,NUM,MAS
      END TYPE TEXTTIO
      TYPE TEXTIO
        TYPE(TEXTTIO), DIMENSION(KMAX) :: TP
      END TYPE TEXTIO
      TYPE(TEXTIO), DIMENSION(NMAX) :: BEXT,CEXT
      TYPE TINTTIO
        REAL, DIMENSION(ISMAX) :: CONC,MAS
      END TYPE TINTTIO
      TYPE TINTIO
        INTEGER :: ISEC
        REAL, DIMENSION(ISMAX) :: PN0,PPHI0,PPSI,NUM
        TYPE(TINTTIO), DIMENSION(KMAX) :: TP
      END TYPE TINTIO
      TYPE(TINTIO), DIMENSION(NMAX) :: BINT,CINT
      INTEGER :: SDIMOD
!
      END MODULE SDI
