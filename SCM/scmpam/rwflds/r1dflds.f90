subroutine r1dflds(cname,avar,j1)
  !
  use iodat
  !
  implicit none
  !
  integer :: ichck
  integer :: it
  !
  character(len=*), intent(in) :: cname !<
  real, intent(out) :: avar !<
  integer, intent(in) :: j1 !<
  !
  ichck=0
  avar=ynax
  do it=1,itot
    if (allocated(ivarv(it)%fld1d) &
        .and. trim(ivar(it)%name) == trim(cname) ) then
      ichck=1
      avar=ivarv(it)%fld1d(j1)
    end if
  end do
  if (ichck==0) then
    print*,'NO VARIABLE ',trim(cname),' IN LIST OF IO VARIABLES'
    call xit('R1DFLDS',-1)
  end if
  !
  !      print '("R1DFLD: ", a10, "   [",i2,"]  [",i2,"-",i2,"]", es12.2)', CNAME,IDIM1,J1T,J2T, sum(avar)/size(avar)
end subroutine r1dflds
