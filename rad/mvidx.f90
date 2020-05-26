!>    \file
!>    \brief Given a monotonic vector V of length N and a value X,
!>           return the index MVIDX such that X is between
!>           V(MVIDX) and V(MVIDX+1).
!!    
!!    @author L. Solheim
!
!-----------------------------------------------------------------------
      INTEGER FUNCTION MVIDX(V,N,X)
!
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * MAY 12/2004 - L.SOLHEIM
!-----------------------------------------------------------------------
!
      IMPLICIT NONE
      REAL :: X    !< Single real value
      REAL :: V(N) !< Monitonic vector (increasing or decreasing)
      INTEGER :: N !< Size of V
      INTEGER :: JL,JM,JU
!
!-----------------------------------------------------------------------
!
      IF(X.EQ.V(1)) THEN
        MVIDX=1
        RETURN
      ENDIF
      IF(X.EQ.V(N)) THEN
        MVIDX=N-1
        RETURN
      ENDIF
      JL=1
      JU=N
10    IF(JU-JL.GT.1) THEN
        JM=(JU+JL)/2
        IF((V(N).GT.V(1)).EQV.(X.GT.V(JM)))THEN
          JL=JM
        ELSE
          JU=JM
        ENDIF
        GOTO 10
      ENDIF
      MVIDX=JL
      RETURN
      END
!
!> \file
!! \subsection ssec_details Details
!! V must be monotonic, either increasing of decreasing.
!! There is no check on whether or not this vector is
!! monotonic.
!! This function returns 1 or N-1 if X is out of range.
!! \n
!! \n
!! Output:
!!\n
!!  \f$ V(MVIDX) \leq X \leq V(MVIDX+1)\f$
