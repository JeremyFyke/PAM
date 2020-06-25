MODULE CHBYSHV


 USE FPDEF
 USE SDPARM

 IMPLICIT NONE

 TYPE CHBYC
   INTEGER(kind = 4) :: ORD
   REAL(R8) :: ERR 
   REAL(R8), ALLOCATABLE, DIMENSION(:) ::  C
 END TYPE CHBYC

 TYPE(CHBYC), ALLOCATABLE, DIMENSION(:) :: CHBYCE
 TYPE(CHBYC), ALLOCATABLE, DIMENSION(:) :: CHBYCI
 
CONTAINS

SUBROUTINE DPHI_CHBYSHV(DPSTAR,CHBYCX)

  IMPLICIT NONE

  TYPE(CHBYC), INTENT(INOUT) :: CHBYCX
  REAL, INTENT(IN) :: DPSTAR

  REAL(R8), PARAMETER        :: RAT_MIN = 0.05  ! Minimum mass/number ratio
  REAL(R8), PARAMETER        :: RAT_MAX = 0.95  ! Maximum mass/number ratio
  INTEGER(kind=4), PARAMETER :: POLY_ORDER = 10 ! Order of polynomial
  REAL(R8) :: DPHI, RAT

  !testing
  INTEGER, PARAMETER :: m = 2
  REAL(R8), DIMENSION(2) :: TEST, CF

  ! eventually will pass in PSI (see PEXT(IS)%PSIB) it differs with ratio
  REAL :: PSI  
  PSI = 1.8 
  
  ALLOCATE(CHBYCX%C(POLY_ORDER))
  CHBYCX%ORD = POLY_ORDER

  TEST = (/ 0.25, 0.75  /)

! Get Chebyshev interpolant coefficients 

  call chebyshev_coefficients(RAT_MIN, RAT_MAX, POLY_ORDER, FUNC, CHBYCX%C,CHBYCX%ERR)
  call chebyshev_interpolant (RAT_MIN, RAT_MAX, POLY_ORDER, CHBYCX%C, m, TEST, CF ) !for testing here, eventually will call 
                                                                                    !this in nm2pla instead of using lookup tables
  print*, CHBYCX%C, 'hhhhhhhhhhhhhhh'
  print*, CHBYCX%ERR, 'oooooo'
  print*, CF, 'llllllllllllll'
  call xit('argh',9)

  CONTAINS

  FUNCTION FUNC(RAT)

    IMPLICIT NONE

    REAL(R8) :: FUNC,RAT,DPHI
    
    CALL GETSD(DPHI,PSI,DPSTAR,RAT)
    FUNC = DPHI

  END FUNCTION FUNC

END SUBROUTINE DPHI_CHBYSHV


SUBROUTINE GETSD(DPHI,PSI,DPSTAR,RAT)

   USE SDCODE
!
   IMPLICIT NONE
!
   REAL(R8), INTENT(OUT) :: DPHI
   REAL(R8), INTENT(IN)  :: RAT
   REAL, INTENT(IN)      :: PSI,DPSTAR
!
   REAL(R8) :: AX,AY,YTHR1,YTHR2,SQTPSI,SIGP,AFUN,AFUNO,ADFUN,DPHIS,AF1,ADF1,AF2,ADF2
   REAL :: AINCR,DPHIMIN,DPHIMAX,DDPHI
   INTEGER :: IND,IOKAY,IOKAYO,IOKAY1,IOKAY2,IIT,ICON
   INTEGER, PARAMETER ::  ITMAX=1001
   REAL, PARAMETER :: YNA=-99999.
   REAL, PARAMETER :: YSMALL=9.E-09
   REAL, PARAMETER :: YLARGE=9.E+30
   REAL(R8) :: YPI = 3.141592653589793238_R8, SQRTPI = 1.7724538509055160273_8
!
!     * DETERMINE ACCURACY TO PREVENT FLOATING POINT OVER/UNDERFLOW
!     * IN CALCULATIONS INVOLVING ERF().
!
   AINCR=0.05
   AX=0.
   YTHR1=YNA
   DO IND=1,1000
     AX=AX+AINCR
     AY=AERF(AX)
     IF ( ABS(AY-1.) <= EPSILON(AY) .AND. ABS(YTHR1-YNA) <= YTINY ) THEN
       YTHR1=AX-AINCR
     ENDIF
   ENDDO
!
!  * CALCULATE CRITICAL FUNCTION FOR A RANGE OF VALUES OF DPHI
!  * TO ESTIMATE APPROXIMATE SOLUTION. THIS WILL SERVE AS A
!  * STARTING POINT FOR NEWTON-RHAPSON ITERATIONS OF THE CRITICAL
!  * FUNCTION.
!
   SQTPSI=SQRT(ABS(PSI))
   SIGP=SIGN(1.,PSI)
   DPHIMIN=-25.
   DPHIMAX= 25.
   DDPHI=(DPHIMAX-DPHIMIN)/REAL(ITMAX-1)
   IOKAY=-9
   DPHIS=0.
   DO IIT=1,ITMAX
     DPHI=DPHIMIN+DDPHI*REAL(IIT-1)
     AFUNO=AFUN
     IOKAYO=IOKAY
     CALL GETF(AFUN,ADFUN,RAT,PSI,DPHI,DPSTAR,SQTPSI,SQRTPI,SIGP,YTHR1,YTHR2,YNA,YLARGE,IOKAY)
     IF ( IIT > 1 .AND. AFUN*AFUNO <= 0. .AND. IOKAY.NE.0 .AND. IOKAYO.NE.0 ) DPHIS=DPHI
   ENDDO
!
!  * CALCULATE DPHI AND ITS DERIVATIVE FOR GIVEN (RAT,PSI) USING 
!  * NEWTON-RHAPSON METHOD. IF THE METHOD CONVERGES AND IF
!  * THE ERROR FUNCTIONS CAN BE EVALUATED, ICON=1, AND THE
!  * RESULT FOR DPHI IS RETURNED.
!
   ICON=0
   IOKAY=1
   IF ( PSI.NE.0. ) THEN
     DPHI=DPHIS
     DO IIT=1,ITMAX
       IF ( IOKAY.NE.0 ) THEN
         CALL GETF(AFUN,ADFUN,RAT,PSI,DPHI,DPSTAR,SQTPSI,SQRTPI,SIGP,YTHR1,YTHR2,YNA,YLARGE,IOKAY)
         CALL GETF(AF1,ADF1,RAT,PSI,DPHI+YSMALL,DPSTAR,SQTPSI,SQRTPI,SIGP,YTHR1,YTHR2,YNA,YLARGE,IOKAY1)
         CALL GETF(AF2,ADF2,RAT,PSI,DPHI-YSMALL,DPSTAR,SQTPSI,SQRTPI,SIGP,YTHR1,YTHR2,YNA,YLARGE,IOKAY2)
         IF ( IOKAY.NE.0 .AND. IOKAY1.NE.0 .AND. IOKAY2.NE.0 .AND. AF1*AF2.LE.0. ) THEN
           ICON=IIT
           GOTO 999 
         ENDIF
         IF ( IOKAY.NE.0 .AND. AFUN.NE.0. .AND.ADFUN.NE.0. ) THEN
           DPHI=DPHI-AFUN/ADFUN
         ENDIF
       ENDIF
     ENDDO
   ENDIF
999  CONTINUE
   IF ( ICON.EQ.0 ) THEN
     DPHI=YNA
   END IF 

END SUBROUTINE GETSD

SUBROUTINE GETF(AFUN,ADFUN,RAT,PSI,DPHI,DPSTAR,SQTPSI,SQRTPI,SIGP,YTHR1,YTHR2,YNA,YLARGE,IOKAY)
!
   USE SDCODE
!
   IMPLICIT NONE
!
   REAL(R8), INTENT(INOUT) :: AFUN, ADFUN
   REAL(R8), INTENT(IN)  :: DPHI,SQTPSI,SQRTPI,SIGP,YTHR1,YTHR2,RAT
   REAL, INTENT(IN)  :: YNA,YLARGE,PSI,DPSTAR
   INTEGER, INTENT(INOUT) :: IOKAY
!
   REAL(R8) :: ASQMIN, ASQMAX, ASQMIN1, ASQMIN2, ASQMAX1, ASQMAX2, &
               ARG1, ARG2, ARG3, ARG4, &
               AERF1, AERF2, AERF3, AERF4, &
               ATERM1, ATERM2, &
               ADERF1, ADERF2, ADERF3, ADERF4

!  * CALCULATE POSSIBLE RANGE FOR SQRT(ABS(PSI)) SO THAT
!  * THE ERROR FUNCTION CALLS DO NOT CAUSE ANY FLOATING POINT
!  * ERRORS.
!
   CALL CHKB(ASQMAX1,ASQMIN1,PSI,DPHI,DPSTAR,SQTPSI,YTHR1,YNA,YLARGE)
   CALL CHKB(ASQMAX2,ASQMIN2,PSI,DPHI,    0.,SQTPSI,YTHR1,YNA,YLARGE)
   ASQMIN=MIN(ASQMIN1,ASQMIN2)
   ASQMAX=MAX(ASQMAX1,ASQMAX2)
!
!  * CALCULATE CRITICAL FUNCTION AND DERIVATIVE.
!
   AFUN=YNA
   ADFUN=YNA
   IOKAY=0
   IF ( SQTPSI.GE.ASQMIN .AND. SQTPSI.LE.ASQMAX ) THEN
      IOKAY=1
      ARG1= SQTPSI*(DPSTAR-DPHI)-SIGP*3./(2.*SQTPSI)
      ARG2=-SQTPSI*DPHI-SIGP*3./(2.*SQTPSI)
      ARG3= SQTPSI*(DPSTAR-DPHI)
      ARG4=-SQTPSI*DPHI
      IF ( PSI.GT.0. ) THEN
        AERF1=AERF(ARG1)
        AERF2=AERF(ARG2)
        AERF3=AERF(ARG3)
        AERF4=AERF(ARG4)
      ENDIF
!
!      * CRITICAL FUNCTION.
!
      ATERM1=EXP(3.*(RAT*DPSTAR-DPHI)-9./(4.*PSI))
      ATERM2=(AERF1-AERF2)/(AERF3-AERF4)
      AFUN=ATERM1-ATERM2
!
!        * DERIVATIVE.
!
      ADERF1=-2.*EXP(-SIGP*ARG1**2)*SQTPSI/SQRTPI
      ADERF2=-2.*EXP(-SIGP*ARG2**2)*SQTPSI/SQRTPI
      ADERF3=-2.*EXP(-SIGP*ARG3**2)*SQTPSI/SQRTPI
      ADERF4=-2.*EXP(-SIGP*ARG4**2)*SQTPSI/SQRTPI
      ADFUN=-3.*ATERM1-((ADERF1-ADERF2)*(AERF3-AERF4) &
                      -(ADERF3-ADERF4)*(AERF1-AERF2)) &
                      /(AERF3-AERF4)**2
   ENDIF
!
   END SUBROUTINE GETF

   SUBROUTINE CHKB(ASQMAX,ASQMIN,PSI,DPHI,DPSTAR,SQTPSI,YTHR1,YNA,YLARGE)
!
   IMPLICIT NONE
!
   REAL(R8), INTENT(OUT) :: ASQMAX,ASQMIN
   REAL(R8), INTENT(IN)  :: DPHI,SQTPSI,YTHR1
   REAL, INTENT(IN)  :: YNA, YLARGE, PSI, DPSTAR
   REAL(R8) :: YTHRES, YTHCRIT 
!
!
   YTHRES=YTHR1
   IF ( DPSTAR.EQ.DPHI ) THEN
        ASQMIN=MAX(3./(2.*YTHRES),SQTPSI)
        ASQMAX=YLARGE
   ELSE
     IF ( PSI.GE.0. ) THEN
       IF ( DPSTAR.LT.DPHI ) THEN
         YTHCRIT=-3.*SQRT(-2.*(DPSTAR-DPHI)/3.)
         IF ( -YTHRES.LE.YTHCRIT ) THEN
           ASQMAX=(-YTHRES-SQRT(YTHRES**2+6.*(DPSTAR-DPHI)))/(2.*(DPSTAR-DPHI))                
           ASQMIN=(-YTHRES+SQRT(YTHRES**2+6.*(DPSTAR-DPHI)))/(2.*(DPSTAR-DPHI))                
         ELSE
           ASQMAX=-ABS(YNA)
           ASQMIN=ABS(YNA)
         ENDIF
       ELSE
         ASQMAX=YTHRES/(DPSTAR-DPHI)
         ASQMIN=(-YTHRES+SQRT(YTHRES**2+6.*(DPSTAR-DPHI)))/(2.*(DPSTAR-DPHI))                
       END IF
     ELSE
       IF ( DPSTAR.GT.DPHI ) THEN
         YTHCRIT=3.*SQRT(2.*(DPSTAR-DPHI)/3.)
         IF ( YTHRES.GE.YTHCRIT ) THEN
           ASQMAX=(YTHRES+SQRT(YTHRES**2-6.*(DPSTAR-DPHI)))/(2.*(DPSTAR-DPHI))                
           ASQMIN=(YTHRES-SQRT(YTHRES**2-6.*(DPSTAR-DPHI)))/(2.*(DPSTAR-DPHI))                
         ELSE
           ASQMAX=-ABS(YNA)
           ASQMIN=ABS(YNA)
         ENDIF
       ELSE
         ASQMAX=-YTHRES/(DPSTAR-DPHI)
         ASQMIN=(YTHRES-SQRT(YTHRES**2-6.*(DPSTAR-DPHI)))/(2.*(DPSTAR-DPHI))                
       END IF
     END IF
   END IF

   END SUBROUTINE CHKB
!
!
!
!*********************************************************************************
!
!  Following is Chebyshev code from https://people.sc.fsu.edu/~jburkardt/f_src/chebyshev/chebyshev.html
!
!*********************************************************************************

subroutine chebyshev_coefficients ( a, b, n, f, c, e )

!*****************************************************************************80
!
!! CHEBYSHEV_COEFFICIENTS determines Chebyshev interpolation coefficients.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    14 September 2011
!
!  Author:
!
!    John Burkardt
!
!  Reference:
!
!    Roger Broucke,
!    Algorithm 446:
!    Ten Subroutines for the Manipulation of Chebyshev Series,
!    Communications of the ACM,
!    Volume 16, Number 4, April 1973, pages 254-256.
!
!    William Press, Brian Flannery, Saul Teukolsky, William Vetterling,
!    Numerical Recipes in FORTRAN: The Art of Scientific Computing,
!    Second Edition,
!    Cambridge University Press, 1992,
!    ISBN: 0-521-43064-X,
!    LC: QA297.N866.
!
!  Parameters:
!
!    Input, real ( kind = 8 ) A, B, the domain of definition.
!
!    Input, integer ( kind = 4 ) N, the order of the interpolant.
!
!    Input, real ( kind = 8 ), external :: F ( X ), an external function.
!
!    Output, real ( kind = 8 ) C(N), the Chebyshev coefficients.
!
!    Output, real err, an estimate of the maximum absolute error.
!
  implicit none

  integer ( kind = 4 ), intent(in ) :: n
  real    ( kind = 8 ), intent(in ) :: a, b
  real    ( kind = 8 ), external :: f
  real    ( kind = 8 ), intent(out) :: c(n), e
  real    ( kind = 8 ) angle, fx(n), fz(n), z(n)
  integer ( kind = 4 ) i, j
  real ( kind = 8 ), parameter :: pi = 3.141592653589793D+00, h=0.5d0
  real ( kind = 8 ) x

  do i = 1, n
    angle = real ( 2 * i - 1, kind = 8 ) * pi / real ( 2 * n, kind = 8 )
    x = cos ( angle )
    x = 0.5D+00 * ( a + b ) + x * 0.5D+00 * ( b - a )
    fx(i) = f ( x );
  end do

  do i = 1, n
    c(i) = 0.0D+00
    do j = 1, n
      angle = real ( ( i - 1 ) * ( 2 * j - 1 ), kind = 8 ) * pi &
        / real ( 2 * n, kind = 8 )
      c(i) = c(i) + fx(j) * cos ( angle )
    end do
  end do

  c(1:n) = 2.0D+00 * c(1:n) / real ( n, kind = 8 )

  ! Estimate maximum error
  do i=1, n
    z(i) = cos(pi*dble(i-1)/dble(n)) * (b-a)*h + (b+a)*h
  end do
  
  call chebyshev_interpolant(a, b, n, c, n, z, fz)
  
  do i=1, n
    fx(i) = f(z(i))
  end do
  
  e = maxval(abs(fx - fz))
  
  return
end


subroutine chebyshev_interpolant ( a, b, n, c, m, x, cf )

!*****************************************************************************80
!
!! CHEBYSHEV_INTERPOLANT evaluates a Chebyshev interpolant.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    14 September 2011
!
!  Author:
!
!    John Burkardt
!
!  Reference:
!
!    Roger Broucke,
!    Algorithm 446:
!    Ten Subroutines for the Manipulation of Chebyshev Series,
!    Communications of the ACM,
!    Volume 16, Number 4, April 1973, pages 254-256.
!
!    William Press, Brian Flannery, Saul Teukolsky, William Vetterling,
!    Numerical Recipes in FORTRAN: The Art of Scientific Computing,
!    Second Edition,
!    Cambridge University Press, 1992,
!    ISBN: 0-521-43064-X,
!    LC: QA297.N866.
!
!  Parameters:
!
!    Input, real ( kind = 8 ) A, B, the domain of definition.
!
!    Input, integer ( kind = 4 ) N, the order of the polynomial.
!
!    Input, real ( kind = 8 ) C(N), the Chebyshev coefficients.
!
!    Input, integer ( kind = 4 ) M, the number of points.
!
!    Input, real ( kind = 8 ) X(M), the point at which the polynomial is
!    to be evaluated.
!
!    Output, real ( kind = 8 ) CF(M), the value of the Chebyshev
!    polynomial at X.
!
  implicit none

  integer ( kind = 4 ) m
  integer ( kind = 4 ) n

  real ( kind = 8 ) a
  real ( kind = 8 ) b
  real ( kind = 8 ) c(n)
  real ( kind = 8 ) cf(m)
  real ( kind = 8 ) di
  real ( kind = 8 ) dip1
  real ( kind = 8 ) dip2
  integer ( kind = 4 ) i
  integer ( kind = 4 ) j
  real ( kind = 8 ) x(m)
  real ( kind = 8 ) y

  do j = 1, m

    dip1 = 0.0D+00
    di = 0.0D+00
    y = ( 2.0D+00 * x(j) - a  - b ) / ( b - a )

    do i = n, 2, -1
      dip2 = dip1
      dip1 = di
      di = 2.0D+00 * y * dip1 - dip2 + c(i)
    end do

    cf(j) = y * di - dip1 + 0.5D+00 * c(1)

  end do

  return
end


subroutine chebyshev_zeros ( n, x )

!*****************************************************************************80
!
!! CHEBYSHEV_ZEROS returns zeroes of the Chebyshev polynomial T(N,X).
!
!  Discussion:
!
!    We produce the Chebyshev zeros in ascending order.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license. 
!
!  Modified:
!
!    14 September 2011
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer ( kind = 4 ) N, the order of the polynomial.
!
!    Output, real ( kind = 8 ) X(N), the zeroes of T(N)(X).
!
  implicit none

  integer ( kind = 4 ) n

  real ( kind = 8 ) angle
  integer ( kind = 4 ) i
  real ( kind = 8 ), parameter :: pi = 3.141592653589793D+00
  real ( kind = 8 ) x(n)

  do i = 1, n
    angle = real ( 2 * ( n - i ) + 1, kind = 8 ) * pi / real ( 2 * n, kind = 8 )
    x(i) = cos ( angle )
  end do

  return
end


subroutine timestamp ( )

!*****************************************************************************80
!
!! TIMESTAMP prints the current YMDHMS date as a time stamp.
!
!  Example:
!
!    31 May 2001   9:45:54.872 AM
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    18 May 2013
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    None
!
  implicit none

  character ( len = 8 ) ampm
  integer ( kind = 4 ) d
  integer ( kind = 4 ) h
  integer ( kind = 4 ) m
  integer ( kind = 4 ) mm
  character ( len = 9 ), parameter, dimension(12) :: month = (/ &
    'January  ', 'February ', 'March    ', 'April    ', &
    'May      ', 'June     ', 'July     ', 'August   ', &
    'September', 'October  ', 'November ', 'December ' /)
  integer ( kind = 4 ) n
  integer ( kind = 4 ) s
  integer ( kind = 4 ) values(8)
  integer ( kind = 4 ) y

  call date_and_time ( values = values )

  y = values(1)
  m = values(2)
  d = values(3)
  h = values(5)
  n = values(6)
  s = values(7)
  mm = values(8)

  if ( h < 12 ) then
    ampm = 'AM'
  else if ( h == 12 ) then
    if ( n == 0 .and. s == 0 ) then
      ampm = 'Noon'
    else
      ampm = 'PM'
    end if
  else
    h = h - 12
    if ( h < 12 ) then
      ampm = 'PM'
    else if ( h == 12 ) then
      if ( n == 0 .and. s == 0 ) then
        ampm = 'Midnight'
      else
        ampm = 'AM'
      end if
    end if
  end if

  write ( *, '(i2,1x,a,1x,i4,2x,i2,a1,i2.2,a1,i2.2,a1,i3.3,1x,a)' ) &
    d, trim ( month(m) ), y, h, ':', n, ':', s, '.', mm, trim ( ampm )

  return
end
END MODULE CHBYSHV
