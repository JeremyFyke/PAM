subroutine tdeqsfc(chno3,cnh3,csoap, &
                   chno3inf,cnh3inf,dgce,g_h_hso4,g_h2_so4,g_h_no3,g_nh4_no3, &
                   t,rho,pimol,piph,dt,ilga,leva)
   use sdparm, only : isaint, mhno3, mnh3, ngasgp, ytiny, ylarge, ina, kints, &
                      sltname,pislti    
   use fpdef,  only : r8
   !
   implicit none
   
   interface 
     subroutine mach_hetv_activity(ne, t, m_h, m_hso4, m_nh4, m_no3, m_so4, &
                                   g_h_hso4, g_h2_so4, g_h_no3, g_nh4_no3,  &
                                   g_nh42_so4, g_nh4_hso4, g_nh43_hso42)
     integer(kind=4),           intent (in) :: ne
     real(kind=4),              intent (in) :: t           (ne)
     real(kind=4),              intent (in) :: m_h         (ne)
     real(kind=4),              intent (in) :: m_hso4      (ne)
     real(kind=4),              intent (in) :: m_nh4       (ne)
     real(kind=4),              intent (in) :: m_no3       (ne)
     real(kind=4),              intent (in) :: m_so4       (ne)
     real(kind=4),              intent(out) :: g_h_hso4    (ne)
     real(kind=4),              intent(out) :: g_h2_so4    (ne)
     real(kind=4),    optional, intent(out) :: g_h_no3     (ne)
     real(kind=4),    optional, intent(out) :: g_nh4_no3   (ne)
     real(kind=4),    optional, intent(out) :: g_nh42_so4  (ne)
     real(kind=4),    optional, intent(out) :: g_nh4_hso4  (ne)
     real(kind=4),    optional, intent(out) :: g_nh43_hso42(ne)
    end subroutine mach_hetv_activity
   end interface
   
   integer, intent(in) :: ilga
   integer, intent(in) :: leva
   real, intent(in) :: dt
   real, intent(in), dimension(ilga,leva) :: cnh3inf, chno3inf
   real, intent(in), dimension(ilga,leva,isaint,kints) :: pimol
   real(r8), intent(in), dimension(ilga,leva,isaint,ngasgp) :: dgce
   real, intent(in), dimension(ilga,leva), target :: t
   real, intent(in), dimension(ilga,leva) :: rho
   real, intent(out), dimension(ilga,leva,isaint) :: chno3, cnh3, csoap, piph
   real, intent(inout), dimension(ilga,leva,isaint), target :: g_h_hso4
   real, intent(inout), dimension(ilga,leva,isaint), target :: g_h2_so4
   real, intent(inout), dimension(ilga,leva,isaint), target :: g_h_no3
   real, intent(inout), dimension(ilga,leva,isaint), target :: g_nh4_no3
   !
   real, dimension(ilga,leva,isaint), target :: h, no3, nh4, hso4, so4
   integer :: il,l,is,ne,kx
   real, parameter        :: tstd = 298.15d0
   real, parameter       :: r = 8.314d0   !gas constant, atm->Pa
   real, parameter       :: rg = 8.3144D0 / 1.01325D+05 ! gas constant, atm->pa
!                : Data arrays for equilibrium constant calculations:
!
!                      data react /
!                   1'1:  HNO3(g_eq) <=> HNO3(aq)',
!                   2'2:  HNO3(aq) <=> H+ + NO3-',
!                   3'3:  NH3(g_eq) <=> NH3(aq)',
!                   4'4:  NH3(aq) + H2O <=> NH4+ + OH-',
!                   5'5:  HSO4- <=> SO4= + H+',
!                   6'6:  NH4HSO4(s) <=> NH4+ + HSO4-',
!                   7'7:  (NH4)2SO4(s) <=> 2 NH4+ + SO4=',
!                   8'8:  (NH4)3H(SO4)2 <=> 3 NH4+ + HSO4- + SO4=',
!                   9'9:  NH4NO3(s) <=> NH3(g_eq) + HNO3(g_eq)',
!                   1'10:  H2O <=> H+ + OH-'/
!                The Equilibrium constants are calculated using the
!                formulae described in Pilinis and Seinfeld,  1987,  from the
!                following table of thermodynamic data.  Sources:  "Lange":  Lange's
!                handbook of chemistry,  14th edition,  1992.  "CRC":  1996 CRC
!                Handbook of Chemistry and Physics.  A&P:  Ansari and Pandis,  1999.
!                "Kim (I)":  Kim et al.(I),  Aerosol Sci and Techn. 1993.
!
!                   Species          Delta Hf0     Delta Gf0      Cp0        Source
!                                  kJ/mol        kJ/mol        J/K/mol
!                HNO3(g)           -134.3         -73.94        53.34       Lange
!                HNO3(aq)          -207.36       -111.34       -86.6        Lange
!                H+                   0             0            0          Lange
!                NO3-              -207.4        -111.3        -86.6        CRC
!                NH3(g)             -45.940       -16.407       35.630      CRC
!                NH3(aq)            -80.29        -26.57        79.9(Kim I) Lange
!                NH4+              -132.51        -79.37        79.9        CRC
!                OH-               -229.99       -157.28      -148.5        Lange
!                HSO4-             -887.3        -755.9        -84.0        CRC
!                SO4=              -909.3        -744.5       -293.0        CRC
!                NH4NO3(s)         -365.56       -184.01       139.3        Lange
!                NH4HSO4(s)       -1026.96       -823.00       127.50       A&P
!                (NH4)2SO4(s)     -1180.85(A&P)  -901.90       187.49       Lange
!                (NH4)3H(SO4)2(s) -2207.00      -1730.00       315.00       A&P
!                H2O               -285.830      -237.129       75.291      Kim (I)
!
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
   real, dimension(ilga,leva) :: khso4, khso4m, kh2o, knh3, knh3h, khno3, kamnitaq
   real, dimension(ilga,leva) :: worka, workb, workc
   real, dimension(ilga,leva,isaint) :: keqtmp
   real :: rt_inv
   real :: work1, work2, work3
   real :: k0(nr)
   real :: p1(nr)
   real :: p2(nr)
   real, parameter :: hdef = 10.**(-3.)
   real, parameter :: hmin = 10.**(-7.)
   real, parameter :: hmax = 10.**(-1.)
   !
   real, pointer, dimension(:) :: g_h_hso4_ptr
   real, pointer, dimension(:) :: g_h2_so4_ptr
   real, pointer, dimension(:) :: g_h_no3_ptr
   real, pointer, dimension(:) :: g_nh4_no3_ptr
   !
   real, pointer, dimension(:) :: t_ptr, h_ptr, no3_ptr, nh4_ptr, hso4_ptr, so4_ptr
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
!  5:  HSO4- <=> SO4= + H+
   k0(5) = exp(-(dg0(10) + dg0(3) - dg0(9)) * rt_inv)
   p1(5) = (-(dh0(10) + dh0(3) - dh0(9)) * rt_inv)
   p2(5) = -(cp0(10) + cp0(3) - cp0(9)) / r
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
!  HSO4- <=> SO4= + H+
       khso4(il,l) = k0(5) * exp(p1(5) * work1 + p2(5) * work2)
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
!
! 5:  HSO4- <=> SO4= + H+
!  Multiply by the square of the H-HSO4 activity coefficient,
!  and divide by the cube of the H2SO4 activity coefficient:
!
   so4  = 0.
   no3  = 0.
   nh4  = 0.
   hso4 = 0.
   do kx=1,kints
     if ( sltname(pislti(kx))=='h2so4        ' ) then
       hso4 = hso4 + pimol(:,:,:,kx)
     endif
     if ( sltname(pislti(kx))=='nh4_hso4     ' ) then
       nh4 = nh4 + pimol(:,:,:,kx)  
       hso4 = hso4 + pimol(:,:,:,kx)  
     endif      
     if ( sltname(pislti(kx))=='nh4_2_so4    ' ) then
       nh4 = nh4 + 2. * pimol(:,:,:,kx)  
       so4 = so4 + pimol(:,:,:,kx)  
     endif      
     if ( sltname(pislti(kx))=='nh4_3_h_so4_2' ) then
       nh4 = nh4 + 3. * pimol(:,:,:,kx)  
       so4 = so4 + 2. * pimol(:,:,:,kx)  
     endif      
     if ( sltname(pislti(kx))=='nh4no3       ' ) then
       nh4 = nh4 + pimol(:,:,:,kx)
       no3 = no3 + pimol(:,:,:,kx)
     endif
   enddo
!
!  pH calculation from HNO3 or NH3 equilibria
! 5:  HSO4- <=> SO4= + H+
!  Multiply by the square of the H-HSO4 activity coefficient,
!  and divide by the cube of the H2SO4 activity coefficient:
!
   h = 0.
   do is=1,isaint
      where (     cnh3inf > ytiny .and. nh4(:,:,is) > ytiny &
           .and. chno3inf > ytiny .and. no3(:,:,is) > ytiny )
       h(:,:,is) = 0.5 * ( g_nh4_no3(:,:,is)**2 * nh4(:,:,is)) &
                 / ( g_h_no3(:,:,is)**2 * knh3h * cnh3inf ) &
                 + 0.5 * (chno3inf * khno3) / (g_h_no3(:,:,is)**2 * no3(:,:,is))
     elsewhere ( so4(:,:,is) > ytiny .and. hso4(:,:,is) > ytiny )
       h(:,:,is) = (hso4(:,:,is) * khso4 * (g_h_hso4(:,:,is)**2) &
              / (g_h2_so4(:,:,is) * g_h2_so4(:,:,is)**2)) / so4(:,:,is)
     elsewhere
       h(:,:,is) = hdef
     end where
     h(:,:,is)=max(min(h(:,:,is),hmax),hmin)
   end do
!
!  aerosol pH
!
   piph=-log10(h)
!
!  activity coefficients for H+/NO3- and NH4/NO3 pairings
!
   ne=ilga*leva
   t_ptr(1:ne) => t(:, :)
   do is=1,isaint
     h_ptr(1:ne)    => h(:,:,is)
     hso4_ptr(1:ne) => hso4(:,:,is)
     nh4_ptr(1:ne)  => nh4(:,:,is)
     no3_ptr(1:ne)  => no3(:,:,is)
     so4_ptr(1:ne)  => so4(:,:,is)
     g_h_hso4_ptr(1:ne)  => g_h_hso4(:,:,is)
     g_h2_so4_ptr(1:ne)  => g_h2_so4(:,:,is)
     g_h_no3_ptr(1:ne)   => g_h_no3(:,:,is)
     g_nh4_no3_ptr(1:ne) => g_nh4_no3(:,:,is)
     call mach_hetv_activity(ne, t_ptr, h_ptr, hso4_ptr, nh4_ptr, no3_ptr, so4_ptr, &
                              g_h_hso4_ptr, g_h2_so4_ptr, g_h_no3_ptr, g_nh4_no3_ptr)
   end do
!
!  product of HNO3(g_eq) and NH3(g_eq) concentrations
!
   do is=1,isaint
     keqtmp(:,:,is) = (no3(:,:,is) * nh4(:,:,is)) * (g_nh4_no3(:,:,is))**2 / kamnitaq(:,:)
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
   csoap = 0.
!
  return
end subroutine tdeqsfc
