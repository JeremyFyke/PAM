subroutine tdeqsfc(chno3,cnh3,chno3inf,cnh3inf,dgce,g_h_no3,g_nh4_no3, &
                   t,rho,amnitmol,piph,dt,ilga,leva)
   use sdparm, only : isaint, mhno3, mnh3, ngasgp, ytiny, ylarge
   use fpdef,  only : r8
   !
   implicit none
   real, intent(in), dimension(ilga,leva) :: cnh3inf, chno3inf
   real, intent(in), dimension(ilga,leva,isaint) :: amnitmol
   real(r8), intent(in), dimension(ilga,leva,isaint,ngasgp) :: dgce
   real, intent(in), dimension(ilga,leva) :: t, rho
   real, intent(out), dimension(ilga,leva,isaint) :: chno3, cnh3, piph
   real, intent(in) :: dt
   real, dimension(ilga,leva,isaint) :: h, no3, nh4
   integer :: ilga
   integer :: leva
   integer :: il,l,is
   real, parameter        :: tstd = 298.15d0
   real, parameter       :: r = 8.314d0   !gas constant, atm->Pa
   real, parameter       :: rg = 8.3144D0 / 1.01325D+05 ! gas constant, atm->pa
   integer,  parameter   :: nsp  = 15       !species in eq rate calculations
   real,  dimension(nsp) :: dh0 = (/ -134.3d0,   -207.36d0,     0.0d0,   -207.4d0,   -45.940d0,       &
                                             -80.29d0,  -132.51d0,  -229.99d0,  -887.3d0,  -909.3d0,          &
                                             -365.56d0,  -1026.96d0,  -1180.85d0,  -2207.00d0,  -285.830d0/)
   real,  dimension(nsp) :: dg0 = (/ -73.94d0,  -111.34d0,    0.0d0,   -111.3d0,   -16.407d0,         &
                                             -26.57d0,  -79.37d0,  -157.28d0,  -755.9d0,  -744.5d0,           &
                                             -184.01d0,  -823.00d0,  -901.90d0,  -1730.00d0,  -237.129d0/)
   real,  dimension(nsp) :: cp0 = (/ 53.34d0,  -86.6d0,    0.0d0,  -86.6d0,   35.630d0,               &
                                             79.9d0,   79.9d0,  -148.5d0,  -84.0d0,  -293.0d0,                &
                                             139.3d0,  127.50d0,  187.49d0,  315.00d0,  75.291d0/)
   integer,  parameter   :: nr   = 10        !number of eq reactions
   real, dimension(ilga,leva) :: kh2o, knh3, knh3h, khno3, kamnitaq
   real, dimension(ilga,leva) :: worka, workb, workc
   real, dimension(ilga,leva,isaint) :: g_h_no3
   real, dimension(ilga,leva,isaint) :: g_nh4_no3
   real, dimension(ilga,leva,isaint) :: keqtmp
   real :: rt_inv
   real :: work1, work2, work3
   real :: k0(nr)
   real :: p1(nr)
   real :: p2(nr)
   real, parameter       :: hdef = 10.**(-3.)
   logical, parameter :: hno3meth = .true.
!
!  (0) Calculate DG0/(RT),  DH0/(RT),  DCp0/R  for each reaction.
!  1:  HNO3(g_eq) <=> HNO3(aq)
   rt_inv = 1.0d3 / (r * tstd)
   k0(1) = exp(-(dg0(2) - dg0(1)) * rt_inv)
   p1(1) = (-(dh0(2) - dh0(1)) * rt_inv)
   p2(1) = -(cp0(2) - cp0(1)) / r
!  2:  HNO3(aq) <=> H+ + NO3-
   k0(2) = exp(-(dg0(3) + dg0(4) - dg0(2)) * rt_inv)
   p1(2) = (-(dh0(3) + dh0(4) - dh0(2)) * rt_inv)
   p2(2) = -(cp0(3) + cp0(4) - cp0(2)) / r
!  3:  NH3(g_eq) <=> NH3(aq)
   k0(3) = exp(-(dg0(6) - dg0(5)) * rt_inv)
   p1(3) = (-(dh0(6) - dh0(5)) * rt_inv)
   p2(3) = -(cp0(6) - cp0(5)) / r
!  4:  NH3(aq) + H2O <=> NH4+ + OH-
   k0(4) = exp(-(dg0(7) + dg0(8) - dg0(15) - dg0(6)) * rt_inv)
   p1(4) = (-(dh0(7) + dh0(8) - dh0(15) - dh0(6)) * rt_inv)
   p2(4) = -(cp0(7) + cp0(8) - cp0(15) - cp0(6)) / r
! 10:  H2O <=> H+ + OH-
   k0(10) = exp(-(dg0(3) + dg0(8) - dg0(15)) * rt_inv)
   p1(10) = (-(dh0(3) + dh0(8) - dh0(15)) * rt_inv)
   p2(10) = -(cp0(3) + cp0(8) - cp0(15)) / r
!
!  Calculate rates for Equilibrium constants
!
   do l=1,leva
     do il=1,ilga
!  temperature-dependent terms
       work1 = tstd / t(il,l) - 1.D0
       work2 = 1.d0 + log(tstd / t(il,l)) - tstd / t(il,l)
!  factor to convert from gas partial pressure (atm) to mol/kg-air.
       work3 = rg * t(il,l) * rho(il,l)
!  HNO3(g_eq) <=> HNO3(aq)
!  HNO3(aq) <=> H+ + NO3-
!  Net  HNO3(g_eq) <=> H+ + NO3-
       khno3(il,l) = (k0(1) * exp(p1(1) * work1 + p2(1) * work2)) * &
                     (k0(2) * exp(p1(2) * work1 + p2(2) * work2)) * work3
!  NH3(g_eq) <=> NH3(aq)
!  NH3(aq) + H2O <=> NH4+ + OH-
!  Net NH3(g_eq) + H2O <=> NH4+ + OH-
       knh3(il,l) = (k0(3) * exp(p1(3) * work1 + p2(3) * work2)) * &
                 (k0(4) * exp(p1(4) * work1 + p2(4) * work2)) * work3
!  H2O <=> H+ + OH-
       kh2o(il,l) = k0(10) * exp(p1(10) * work1 + p2(10) * work2)
!  NH4NO3(s) <=> NH3(g_eq) + HNO3(g_eq)
!  Net NH3(g_eq) + H+ <=> NH4+
       knh3h(il,l) = knh3(il,l) / kh2o(il,l)      
!  HNO3(g_eq) + NH3(g_aq) <=> NH4+ + NO3-
       kamnitaq(il,l) = khno3(il,l) * knh3h(il,l)
     end do
   end do
   no3 = amnitmol
   nh4 = amnitmol
!  pH calculation from HNO3 or NH3 equilibria
   h = 0.
   if ( hno3meth ) then
     do is=1,isaint
       where ( chno3inf > 0. )
         h(:,:,is) = (chno3inf * khno3) / (g_h_no3(:,:,is)**2 * no3(:,:,is))
       elsewhere
         h(:,:,is) = hdef
       end where
     end do 
   else
     do is=1,isaint
       where ( cnh3inf > 0. )
         h(:,:,is) = ( g_nh4_no3(:,:,is)**2 * nh4(:,:,is)) &
                   / ( g_h_no3(:,:,is)**2 * knh3h * cnh3inf )
       elsewhere
         h(:,:,is) = hdef
       end where
     end do 
   end if
!
!  aerosol pH
!
   piph=-log10(h)
!
!  activity coefficients for H+/NO3- and NH4/NO3 pairings
!
   call ammnit_activity(t, h, nh4, no3, g_h_no3, g_nh4_no3, ilga, leva)
!
!  product of HNO3(g_eq) and NH3(g_eq) concentrations
!
   do is=1,isaint
     keqtmp(:,:,is) = (amnitmol(:,:,is) * g_nh4_no3(:,:,is))**2 / kamnitaq(:,:)
   end do
!
!  particle surface concentrations
!
   do is=1,isaint
     where (abs(dgce(:,:,is,mnh3)) > ytiny .and. abs(dgce(:,:,is,mhno3)) > ytiny)
       worka(:,:) = dgce(:,:,is,mnh3)/dgce(:,:,is,mhno3)
       workb = worka*cnh3inf - chno3inf
       workc = -worka*keqtmp(:,:,is)
       chno3(:,:,is) = 0.5 * (-workb + sqrt(workb**2 - 4. * workc))
     else where
       chno3(:,:,is)=chno3inf
     end where
   end do
   where ( chno3 > ytiny )
     cnh3 = keqtmp/chno3
   else where
     cnh3 = 0.
   end where
!
end subroutine tdeqsfc
