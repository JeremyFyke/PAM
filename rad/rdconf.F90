!>    \file
!>    \brief Read in PAM configuration data
!!
!
!-----------------------------------------------------------------------
subroutine rdconf(nurad)
  !
  use rdmod, only : somgt2,idim2,sabst2,sextt2,sgt2
  !
  implicit none
  !
  integer, intent(in) :: nurad !< File unit number
  integer, dimension(4) :: istatus !<
  integer :: irec !<
  integer :: ii !<
  !
  if (nurad>0) then
    do irec=1,idim2
      read(nurad,'(6(1X,E14.7))') (sextt2(irec, ii), ii = 1, 6)
      read(nurad,'(5(1X,E14.7))') (somgt2(irec, ii), ii = 1, 5)
      read(nurad,'(5(1X,E14.7))')   (sgt2(irec, ii), ii = 1, 5)
      read(nurad,'(9(1X,E14.7))') (sabst2(irec, ii), ii = 1, 9)
    end do
  end if

#ifdef ECCCGEM
    istatus = -1
    ! broadcast read variables to all processes
    call rpn_comm_bcast(sextt2, idim2*6, "MPI_REAL", 0, "GRID", istatus(1))
    call rpn_comm_bcast(somgt2, idim2*5, "MPI_REAL", 0, "GRID", istatus(2))
    call rpn_comm_bcast(sgt2,   idim2*5, "MPI_REAL", 0, "GRID", istatus(3))
    call rpn_comm_bcast(sabst2, idim2*9, "MPI_REAL", 0, "GRID", istatus(4))
    if (any(istatus < 0)) then
       write(*, *) 'sdconf rpn_comm_bcast 2 error', istatus
    end if
#endif

end subroutine rdconf
