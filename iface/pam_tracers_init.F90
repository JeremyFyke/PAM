!>\file
!>\brief Initialization function for PAM tracers.
!!
!! @author Deji Akingunola
!

 integer function pam_tracers_init(start_idx)
   use tracers_info_mod, only: iaindt, igs6, igsp, ntracp, init_agcm_tracers, tracer_add
   implicit none

   integer, intent(in) :: start_idx

   integer :: ii, idx
   character(len=2) :: ia_name

   pam_tracers_init = -1

   iaindt = start_idx + 1     ! Index of the first PAM aerosol tracers
   ntracp = 24                ! Total number of PAM aerosol components

   !** Set the default attributes for the tracers species
   idx = start_idx
   do ii = 1, ntracp
      idx = idx + 1
      write(ia_name, '(i2.2)') ii
      init_agcm_tracers(idx) % name     = " A"//ia_name
      init_agcm_tracers(idx) % lng_name = "PAM aerosol specie "//ia_name
      init_agcm_tracers(idx) % adv      = 1
      init_agcm_tracers(idx) % phs      = 1
      init_agcm_tracers(idx) % srf      = 0
      init_agcm_tracers(idx) % wet      = 1
      init_agcm_tracers(idx) % dry      = 1
      init_agcm_tracers(idx) % cch      = 1
      init_agcm_tracers(idx) % ic       = 0
      init_agcm_tracers(idx) % mw       = -1.0
      init_agcm_tracers(idx) % xpow     = 1.0
      init_agcm_tracers(idx) % bndc     = 0
   end do
   !
   !                    |indx| Name  |   Description             |ADV|PHS|SRF|WET|DRY|CCH|IC | MW   |    XREF |XPOW|
   call tracer_add(idx, igs6, ' GS6', 'H2SO4                     ', 1,  1,  0,  1,  1,  1,  0, -1.00, 2.00E-11, 1.00)
   call tracer_add(idx, igsp, ' GSP', 'SOA PRECURSORS            ', 1,  1,  0,  1,  1,  1,  0, -1.00, 2.20E-10, 1.00)
 
   ! Set over-rides for 'A05', 'A06', 'A20', and 'A21'
   init_agcm_tracers(start_idx+5) % wet = -1 ; init_agcm_tracers(start_idx+5) % cch = -1
   init_agcm_tracers(start_idx+6) % wet = -1 ; init_agcm_tracers(start_idx+6) % cch = -1
   init_agcm_tracers(start_idx+20) % wet = -1 ; init_agcm_tracers(start_idx+20) % cch = -1
   init_agcm_tracers(start_idx+21) % wet = -1 ; init_agcm_tracers(start_idx+21) % cch = -1

   ! Set the reference 'xref' values for each tracer species'
   init_agcm_tracers(start_idx+1)  % xref = 2.00E-09
   init_agcm_tracers(start_idx+2)  % xref = 2.80E-08
   init_agcm_tracers(start_idx+3)  % xref = 5.50E-07
   init_agcm_tracers(start_idx+4)  % xref = 1.60E-06
   init_agcm_tracers(start_idx+5)  % xref = 1.40E-10
   init_agcm_tracers(start_idx+6)  % xref = 1.60E-10
   init_agcm_tracers(start_idx+7)  % xref = 2.80E-10
   init_agcm_tracers(start_idx+8)  % xref = 4.00E-11
   init_agcm_tracers(start_idx+9)  % xref = 2.40E-10
   init_agcm_tracers(start_idx+10) % xref = 8.00E-09
   init_agcm_tracers(start_idx+11) % xref = 8.00E-10
   init_agcm_tracers(start_idx+12) % xref = 4.10E-09
   init_agcm_tracers(start_idx+13) % xref = 2.40E-10
   init_agcm_tracers(start_idx+14) % xref = 5.20E-11
   init_agcm_tracers(start_idx+15) % xref = 2.80E-09
   init_agcm_tracers(start_idx+16) % xref = 1.30E+08
   init_agcm_tracers(start_idx+17) % xref = 8.60E+06
   init_agcm_tracers(start_idx+18) % xref = 8.00E+08
   init_agcm_tracers(start_idx+19) % xref = 4.80E+07
   init_agcm_tracers(start_idx+20) % xref = 4.00E+08
   init_agcm_tracers(start_idx+21) % xref = 5.00E+08
   init_agcm_tracers(start_idx+22) % xref = 1.80E+09
   init_agcm_tracers(start_idx+23) % xref = 3.60E+09
   init_agcm_tracers(start_idx+24) % xref = 1.50E+07

   pam_tracers_init = idx

   return
 end function pam_tracers_init
