!> \file
!> \brief Size distribution data
!!
!! @author Knut von Salzen
!
!-----------------------------------------------------------------------
subroutine sdinp(npnt,kextt,kintt,imodee,imodei)
  !
  use sdinfo, only : cemodr,cenum,cesig,cimfr,cisfr,cimodr,cinum,cisig,sd,sdext,sdint,gas
  use sdparm, only : yna,ytiny,aintf,wso4,wsoap,wno3,wnh4,wbc,wamsul,kintso4,kintnh4
  !
  implicit none
  !
  integer, parameter :: nulst=77 !<
  integer, intent(out) :: npnt !< Total number of size distributions
  integer, intent(out) :: kextt !< Number of externally mixed species
  integer, intent(out) :: kintt !< Number of internally mixed species
  integer, intent(out) :: imodee !< Number of externally mixed log-normal modes
  integer, intent(out) :: imodei !< Number of internally mixed log-normal modes
  real, allocatable, dimension(:,:) :: timfr
  integer :: im !<
  integer :: kx !<
  namelist /sdinfb/ sd
  namelist /sdinf/ sdint,sdext
  namelist /gasinf/ gas
  !
  open(nulst,file='SDPAR')
  read(nulst,nml=sdinfb,end=1001)
  rewind(nulst)
  read(nulst,nml=sdinf,end=1001)
  do im=1,sd%imodei
    sdint%mode(im)%tp(:)%mfr=yna
    sdint%mode(im)%tp(:)%sfr=yna
  end do
  rewind(nulst)
  read(nulst,nml=sdinf,end=1001)
  close(nulst)
  open(nulst,file='GASPAR')
  read(nulst,nml=gasinf,end=1001)
  close(nulst)
  !
  npnt=sd%npnt
  kextt=sd%kextt
  kintt=sd%kintt
  imodee=sd%imodee
  imodei=sd%imodei
  !
  if (kextt > 0) then
    allocate(cenum (npnt,imodee,kextt))
    allocate(cesig (npnt,imodee,kextt))
    allocate(cemodr(npnt,imodee,kextt))
    do im=1,imodee
      do kx=1,kextt
        cenum (:,im,kx)=sdext%mode(im)%tp(kx)%num
        cesig (:,im,kx)=sdext%mode(im)%tp(kx)%sig
        cemodr(:,im,kx)=sdext%mode(im)%tp(kx)%modr
      end do
    end do
  end if
  if (kintt > 0) then
    allocate(cinum (npnt,imodei))
    allocate(cisig (npnt,imodei))
    allocate(cimodr(npnt,imodei))
    allocate(cimfr (npnt,imodei,kintt))
    allocate(cisfr (npnt,imodei,kintt))
    allocate(timfr (npnt,imodei))
    do im=1,imodei
      cinum (:,im)=sdint%mode(im)%num
      cisig (:,im)=sdint%mode(im)%sig
      cimodr(:,im)=sdint%mode(im)%modr
      do kx=1,kintt
        if (abs(sdint%mode(im)%tp(kx)%mfr-yna) > ytiny) then 
          cimfr(:,im,kx)=sdint%mode(im)%tp(kx)%mfr
          timfr(:,im)=timfr(:,im)+cimfr(:,im,kx) 
        end if
        if (abs(sdint%mode(im)%tp(kx)%sfr-yna) > ytiny) then 
          cisfr(:,im,kx)=sdint%mode(im)%tp(kx)%sfr
          timfr(:,:)=0.
        end if
      end do
    end do
    do kx=1,kintt
      if (abs(sdint%mode(1)%tp(kx)%sfr-yna) > ytiny) then
        if ( aintf%tp(kx)%name == 'SULFCOMP' ) then
          if ( kintso4 > 0 .and. kintnh4 > 0 ) then
            cimfr(:,:,kx)=cisfr(:,:,kx)*wso4
          else
            cimfr(:,:,kx)=cisfr(:,:,kx)*wamsul
          end if
          timfr(:,:)=timfr(:,:)+cimfr(:,:,kx) 
        end if
        if ( aintf%tp(kx)%name == 'ORGCOMP' ) then
          cimfr(:,:,kx)=cisfr(:,:,kx)*wsoap
          timfr(:,:)=timfr(:,:)+cimfr(:,:,kx) 
        end if
        if ( aintf%tp(kx)%name == 'BLKCARB' ) then
          cimfr(:,:,kx)=cisfr(:,:,kx)*wbc
          timfr(:,:)=timfr(:,:)+cimfr(:,:,kx) 
        end if
        if ( aintf%tp(kx)%name == 'AMMONIUM' ) then
          cimfr(:,:,kx)=cisfr(:,:,kx)*wnh4
          timfr(:,:)=timfr(:,:)+cimfr(:,:,kx) 
        end if
        if ( aintf%tp(kx)%name == 'NITRATE' ) then
          cimfr(:,:,kx)=cisfr(:,:,kx)*wno3
          timfr(:,:)=timfr(:,:)+cimfr(:,:,kx) 
        end if
      end if
    end do
    do kx=1,kintt
      cimfr(:,:,kx)=cimfr(:,:,kx)/timfr(:,:)
    end do
    deallocate(timfr)
  end if
  !
  close(nulst)
  !
  return
  1001 call xit('SDINP',-1)
  !
end subroutine sdinp
