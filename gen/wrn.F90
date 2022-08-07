!> \file
!> \brief Prints out warning message.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine wrn(name,n)
  !
  implicit none
  !
  integer :: i !<
  integer, intent(in) :: n !<
  character(len=*) :: name !<
  character(len=4) :: dash !<
  character(len=4) :: star !<
  character(len=8) :: name8 !<
  !
  data dash /'----'/, star /'****'/
  !---------------------------------------------------------------------
  !
  name8 = name
  if (n>=0) write(6,6010) (dash,i=1,2),name8,(dash,i=1,17),n
  !
  if (n<0) write(6,6010) (star,i=1,2),name8,(star,i=1,17),n
  !
6010 format('0',2a4,'  warning  ',a8,17a4,i8)
end subroutine wrn
