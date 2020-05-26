!>    \file
!>    \brief Read in PAM configuration data
!!    
!
!-----------------------------------------------------------------------
    SUBROUTINE RDCONF(NURAD)
!-----------------------------------------------------------------------
!
    USE RDMOD
!
    IMPLICIT NONE
!
    INTEGER, INTENT(IN) :: NURAD !< File unit number
    INTEGER :: ISTATUS, IREC 
!
     IF (NURAD>0) THEN
        DO IREC=1,IDIM2
            READ(NURAD,'(6(1X,E14.7))') SEXTT2(IREC,:)
            READ(NURAD,'(5(1X,E14.7))') SOMGT2(IREC,:)
            READ(NURAD,'(5(1X,E14.7))')   SGT2(IREC,:)
            READ(NURAD,'(9(1X,E14.7))') SABST2(IREC,:)
        ENDDO
    ENDIF

#ifdef GM_PAM
    ! Broadcast read variables to all processes
    call RPN_COMM_bcast(SEXTT2, IDIM2*6, "MPI_REAL", 0, "GRID", istatus)
    call RPN_COMM_bcast(SOMGT2, IDIM2*5, "MPI_REAL", 0, "GRID", istatus)
    call RPN_COMM_bcast(  SGT2, IDIM2*5, "MPI_REAL", 0, "GRID", istatus)
    call RPN_COMM_bcast(SABST2, IDIM2*9, "MPI_REAL", 0, "GRID", istatus)
#endif

    END SUBROUTINE RDCONF
