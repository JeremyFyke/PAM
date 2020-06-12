      MODULE SPLINE
!-----------------------------------------------------------------------
!     
      USE FPDEF
      USE SDPARM
!
      IMPLICIT NONE
!
      TYPE SPLFIT
        CHARACTER(LEN=7) :: FITPARAM
        REAL, ALLOCATABLE, DIMENSION(:) :: T
        REAL, ALLOCATABLE, DIMENSION(:) :: C 
        INTEGER :: K
      END TYPE SPLFIT
!
      TYPE(SPLFIT) :: SPL_E123
      TYPE(SPLFIT) :: SPL_E45
      TYPE(SPLFIT) :: SPL_I
!
      CONTAINS
!
      SUBROUTINE TEST(IS,KPT)
! 
        IMPLICIT NONE
!
        INTEGER, INTENT(IN) :: IS
        LOGICAL, INTENT(IN) :: KPT
        REAL :: TT, RAT0, DRATB, DRATX, RATB, PHILX, PHIRX, DPHI, WEIGF
        INTEGER :: IDRB, IR
        TYPE(PTRANT), ALLOCATABLE, DIMENSION(:) :: PTRANS
        INTEGER, PARAMETER :: I = 1

        ALLOCATE(PTRANS(I)) 
        ALLOCATE(PTRANS(I)%PHIB (IDRBM))
        ALLOCATE(PTRANS(I)%DPHIB(IDRBM))
!
!       * COPY PARAMETERS SPECIFIC TO INTERNALLY RESP. EXTERNALLY
!       * MIXED TYPES OF AEROSOL FROM PERMANENT TO TEMPORARY MEMORY.
!
        IF ( KPT .EQV. .TRUE.) THEN
            PTRANS(I)%IDRB       =PEXT(IS)%IDRB
            PTRANS(I)%PHIB (:)%VL=PEXT(IS)%PHIB (:)%VL
            PTRANS(I)%PHIB (:)%VR=PEXT(IS)%PHIB (:)%VR
            PTRANS(I)%DPHIB(:)%VL=PEXT(IS)%DPHIB(:)%VL
            PTRANS(I)%DPHIB(:)%VR=PEXT(IS)%DPHIB(:)%VR
        ELSE
            PTRANS(I)%IDRB       =PINT(IS)%IDRB
            PTRANS(I)%PHIB (:)%VL=PINT(IS)%PHIB (:)%VL
            PTRANS(I)%PHIB (:)%VR=PINT(IS)%PHIB (:)%VR
            PTRANS(I)%DPHIB(:)%VL=PINT(IS)%DPHIB(:)%VL
            PTRANS(I)%DPHIB(:)%VR=PINT(IS)%DPHIB(:)%VR
        ENDIF
        
        IDRB=PTRANS(I)%IDRB
        RATB=1./REAL(IDRB)
        DRATB=1./REAL(IDRB)
        DO TT=0.01, 0.99, 0.01
          RAT0 = TT
          IR=MIN(NINT(RAT0*IDRB+0.5),IDRB)
          DRATX=RAT0-REAL(IR-1)*DRATB
          WEIGF=1.-DRATX/DRATB
          PHILX = PTRANS(I)%PHIB(IR)%VL + DRATX*PTRANS(I)%DPHIB(IR)%VL
          PHIRX = PTRANS(I)%PHIB(IR)%VR - (DRATB-DRATX)*PTRANS(I)%DPHIB(IR)%VR
          DPHI  = WEIGF*PHILX+(1.-WEIGF)*PHIRX
          print '(F6.4,",",F10.6)', RAT0,DPHI
        ENDDO
        print*, 'endooooo'
!
        DEALLOCATE(PTRANS)
!
      END SUBROUTINE TEST


      SUBROUTINE READFITS(SPLFIT1, SPLFIT2, SPLFIT3)
!
       IMPLICIT NONE
       TYPE(SPLFIT) :: SPLFIT1
       TYPE(SPLFIT) :: SPLFIT2
       TYPE(SPLFIT) :: SPLFIT3
       ALLOCATE(SPLFIT1%T(192))
       ALLOCATE(SPLFIT1%C(192))
       ALLOCATE(SPLFIT2%T(197))
       ALLOCATE(SPLFIT2%C(197)) 
       ALLOCATE(SPLFIT3%T(103))
       ALLOCATE(SPLFIT3%C(103)) 
!
!
       OPEN(18,FILE='SPLINE_FITS_DPHI_E123',STATUS='OLD')
       read (18, *)
       read (18, *)
       read (18, *) SPLFIT1%T
       read (18, *)
       read (18, *) SPLFIT1%C
       read (18, *)
       read (18, *) SPLFIT1%K
       CLOSE(18)
!
       OPEN(16,FILE='SPLINE_FITS_DPHI_E45',STATUS='OLD')
       read (16, *)
       read (16, *)
       read (16, *) SPLFIT2%T
       read (16, *)
       read (16, *) SPLFIT2%C
       read (16, *)
       read (16, *) SPLFIT2%K
       CLOSE(16)
!
       OPEN(17,FILE='SPLINE_FITS_DPHI_I',STATUS='OLD')
       read (17, *)
       read (17, *)
       read (17, *) SPLFIT3%T
       read (17, *)
       read (17, *) SPLFIT3%C
       read (17, *)
       read (17, *) SPLFIT3%K
       CLOSE(17)
!     
      END SUBROUTINE READFITS
!
!
      SUBROUTINE SPLEV(t,n,c,k,x,y)
!   
!----------------------------------------------------------------------
!       subroutine splev evaluates a spline s(x) of degree k, given in 
!       its b-spline representation.
!      
!       calling sequence:
!          call splev(t,n,c,k,x,y)
!      
!       input parameters:
!         t    : array,length n, which contains the position of the knots.
!         n    : integer, giving the total number of knots of s(x).
!         c    : array,length n, which contains the b-spline coefficients.
!         k    : integer, giving the degree of s(x).
!         x    : point where s(x) must be evaluated.
!      
!       output parameter:
!         y    :  value at x
!      
!       other subroutines required: fpbspl.
!      
!       references :
!         de boor c  : on calculating with b-splines, j. approximation theory
!                      6 (1972) 50-62.
!         cox m.g.   : the numerical evaluation of b-splines, j. inst. maths
!                      applics 10 (1972) 134-149.
!         dierckx p. : curve and surface fitting with splines, monographs on
!                      numerical analysis, oxford university press, 1993.
!      
!       author :
!         p.dierckx
!         dept. computer science, k.u.leuven
!         celestijnenlaan 200a, b-3001 heverlee, belgium.
!         e-mail : Paul.Dierckx@cs.kuleuven.ac.be
!      
!       latest update : march 1987
!      
!      + pearu: 11 aug 2003
!      +   - disabled cliping x values to interval [min(t),max(t)]
!      +   - removed the restriction of the orderness of x values
!      +   - fixed initialization of sp to double precision value
!   ------------------------------------------------------------------------------
!   
       USE FPDEF
!      
       IMPLICIT NONE
!     
       INTEGER, INTENT(IN)  :: n, k
       REAL, INTENT(IN)  :: x
       REAL, INTENT(IN), DIMENSION(n)  :: t, c
       REAL, INTENT(OUT) :: y
!      
!      LOCAL VARIABLES
!      
       INTEGER :: i, j, k1, l, ll, l1, nk1, k2
       REAL :: sp, tb, te, arg
       REAL, DIMENSION(20) :: h
!      
!      Fetch tb and te, the boundaries of the approximation interval.
!     
       k1 = k + 1
       k2 = k1 + 1
       nk1 = n - k1
       tb = t(k1)
       te = t(nk1 + 1)
       l = k1
       l1 = l + 1
!     
!      fetch a new x-value arg.
!    
       arg = x
!      
!      Deal with cases wher arg is not in the support
!    
       IF (arg .lt. tb) THEN
           arg = tb
       ENDIF
       IF (arg .gt. te) THEN
           arg = te
       ENDIF
!      
!        Search for knot interval t(l) <= arg < t(l+1)
!      
       DO WHILE ((arg .ge. t(l) .or. l1 .eq. k2) .EQV. .FALSE.)
           l1 = l
           l = l - 1
       ENDDO
       DO WHILE ((arg .lt. t(l1) .or. l .eq. nk1) .EQV. .FALSE.)
           l = l1
           l1 = l + 1
       ENDDO
!      
!      Evaluate the non-zero b-splines at arg.
!      
       CALL FPBSPL(t, n, k, arg, l, h)
!      
!      find the value of s(x) at x=arg.
! 
       sp = 0.0
       ll = l - k1
       DO j = 1, k1
           ll = ll + 1
           sp = sp + c(ll)*h(j)
       ENDDO
       y = sp    
      END SUBROUTINE SPLEV
!
      SUBROUTINE FPBSPL(t,n,k,x,l,h)
!   
!----------------------------------------------------------------------
!       Subroutine FPBSPL evaluates the (k+1) non-zero b-splines of
!       degree k at t(l) <= x < t(l+1) using the stable recurrence
!       relation of de boor and cox.
!       Travis Oliphant  2007
!         changed so that weighting of 0 is used when knots with
!           multiplicity are present.
!         Also, notice that l+k <= n and 1 <= l+1-k
!           or else the routine will be accessing memory outside t
!           Thus it is imperative that that k <= l <= n-k but this
!           is not checked.
!----------------------------------------------------------------------
!
        USE FPDEF
!       
        IMPLICIT NONE
!
        INTEGER, INTENT(IN)  :: n, k, l
        REAL, INTENT(IN)  :: x
        REAL, INTENT(IN), DIMENSION(n)  :: t
        REAL, INTENT(OUT), DIMENSION(20)  :: h
!       
!       LOCAL VARIABLES
!       
        REAL :: f, one
        INTEGER :: i, j, li, lj
        REAL, DIMENSION(19) :: hh
!
        h(1) = 1.0
        DO j=1,k
          DO i=1,j
            hh(i) = h(i)
          ENDDO
          h(1) = 0.0
          DO i=1,j
            li = l+i
            lj = li-j
            IF (t(li) .ne. t(lj)) THEN
              f = hh(i)/(t(li)-t(lj)) 
              h(i) = h(i)+f*(t(li)-x)
              h(i+1) = f*(x-t(lj))
            ELSE
              h(i+1) = 0.0 
              RETURN
            ENDIF
          ENDDO
        ENDDO
      END SUBROUTINE FPBSPL
!
      END MODULE SPLINE 
