!> \file
!> \brief Chemical parameters required for in-cloud oxidation of S(IV).
!        This subroutine provides thermodynamic equilibrium constants
!        and chemical reaction rates in cloud liquid water.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------
subroutine equip (ilg,ilev,neqp,ilevi,il1,il2,achpa,atemp)
  !
  use fpdef, only : r8
  !
  implicit none
  !
  real, dimension(ilg,ilev) :: atemp !<
  real(r8), dimension(ilg,ilev,neqp) :: achpa !<
  !
  real(r8) :: temp !<
  real(r8) :: ptoconc !<
  integer :: ilg !<
  integer :: ilev !<
  integer :: neqp !<
  integer :: ilevi !<
  integer :: il1 !<
  integer :: il2 !<
  integer :: l !<
  integer :: il !<
  !-----------------------------------------------------------------------
  !
  do l=ilevi,ilev
    do il=il1,il2
      temp=atemp(il,l)
      ptoconc=temp*0.08205_r8 ! convert gas partial pressure to mol/litre
      ! SO2(g) + H2O <-> SO2 (L1990)
      achpa(il,l,1) = ptoconc*12.301e-01_r8* &
           exp(3120._r8*(1._r8/temp-1._r8/298._r8))
      ! SO2(g) + H2O <-> SO2 <-> H+ + HSO3- (L1990)
      achpa(il,l,2) = ptoconc*20.912e-03_r8* &
                        exp(5210._r8*(1._r8/temp-1._r8/298._r8))
      ! SO2(g) + H2O <-> SO2 <-> H+ + HSO3- <-> 2H+ + SO3-- (L1990)
      achpa(il,l,3) = ptoconc*12.547e-10_r8* &
                        exp(6330._r8*(1._r8/temp-1._r8/298._r8))
      ! CO2(g) + H2O <-> H2CO3 (L1990)
      achpa(il,l,4) = ptoconc*31.11e-03_r8* &
           exp(2423._r8*(1._r8/temp-1._r8/298._r8))
      ! CO2(g) + H2O <-> H2CO3 <-> H+ + HCO3- (L1990)
      achpa(il,l,5) = ptoconc*13.374e-09_r8* &
           exp(1510._r8*(1._r8/temp-1._r8/298._r8))
      ! H2O2(g) + H2O <-> H2O2 (L1990)
      achpa(il,l,6) = ptoconc*97.e+03_r8* &
           exp(6600._r8*(1._r8/temp-1._r8/298._r8))
      ! O3(g) + H2O <-> O3 (L1990)
      achpa(il,l,7) = ptoconc*115.e-04_r8* &
           exp(2560._r8*(1._r8/temp-1._r8/298._r8))
      ! HNO3(g) + H2O <-> H+ + NO3- (K1993)
      achpa(il,l,8) = ptoconc*2511.e+03_r8* &
                        exp(29.1657_r8*(298._r8/temp-1._r8) &
                        + 16.8322_r8*(1._r8+log(298._r8/temp)-298._r8/temp))
      ! NH3(g) + H+ + H2O <-> NH4+ (K1993)
      achpa(il,l,9) = ptoconc*102.97e+09_r8* &
                        exp(34.8536_r8*(298._r8/temp-1._r8) &
                        -5.3930_r8*(1._r8+log(298._r8/temp)-298._r8/temp))
      ! HCL(g) + H2O <-> H+ + CL- (K1993)
      achpa(il,l,10) = ptoconc*1970.4e+03_r8* &
                         exp(30.2355_r8*(298._r8/temp-1._r8) &
                         + 19.9083_r8*(1._r8+log(298._r8/temp)-298._r8/temp))
      ! O3 + S(IV) -> S(VI) + O2 (L1990)
      achpa(il,l,11) = 4.4e+11_r8*exp(-4131._r8/temp)
      achpa(il,l,12) = 2.6e+03_r8*exp(-966._r8 /temp)
      ! H2O2 + S(IV) -> S(VI) + H2O (L1990)
      achpa(il,l,13) = 8.0e+04_r8*exp(-3650._r8*(1._r8/temp-1._r8/298._r8))
    end do
  end do
  !
end subroutine equip
!
!>    \file
!!    \subsection ssec_details Details
!!    List of references
!!    | Key   | Reference |
!!    |:------|:---------------------------------------------------------------------|
!!    | L1990 | Leighton H.G., Yau M.K., Macdonald A.M., Pitre J.S., Giles A., 1990,
!!    A numerical simulation of the chemistry of a rainband, Atmospheric Environment, 24 (5),
!!    1211-1217. |
!!    | K1993 | Kim Y. P., Seinfeld J.H., Saxena P., 1993, Atmospheric gas-aerosol
!!    equilibrium I. thermodynamic model, Aerosol Science and Technology, 19, 157-181.
