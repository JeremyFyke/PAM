!> \file
!> \brief Subrid-scale tracer mixing ratios.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine sgrdtrac (xatr,xctr,xtrfrc,xtr,zclf,zcthr,ysmall,ilga,leva)
  !
  implicit none
  !
  integer, intent(in) :: ilga,leva !<
  real, intent(inout), dimension(ilga,leva) :: xtrfrc !<
  real, intent(in), dimension(ilga,leva) :: xtr !<
  real, intent(in), dimension(ilga,leva) :: zclf !<
  real, intent(in) :: zcthr !<
  real, intent(in) :: ysmall !<
  real, intent(out), dimension(ilga,leva) :: xatr,xctr !<
  real, dimension(ilga,leva) :: tmpscl !<
  !
  tmpscl=1.
  where (zclf < zcthr .and. (1.-zclf) < zcthr)
    where (xtrfrc < -ysmall)
      tmpscl=-xtr*(1.-zclf)/xtrfrc
    else where (xtrfrc > ysmall)
      tmpscl=xtr*zclf/xtrfrc
    else where
      tmpscl=0.
    end where
  end where
  tmpscl=max(min(tmpscl,1.),0.)
  xtrfrc=tmpscl*xtrfrc
  xatr=xtr
  xctr=xtr
  where (zclf < zcthr .and. (1.-zclf) < zcthr)
    xctr=xctr-xtrfrc/zclf
    xatr=xatr+xtrfrc/(1.-zclf)
  end where

end subroutine sgrdtrac
