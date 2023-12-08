subroutine ammnit_activity(t, m_h, m_nh4, m_no3, g_h_no3, g_nh4_no3, ilga, leva)
   use sdparm, only : isaint
   use compar, only : hetv_activity_method
   implicit none
!
   integer,           intent (in) :: ilga,leva
   real,              intent (in) :: t           (ilga,leva)
   real,              intent (in) :: m_h         (ilga,leva,isaint)
   real,              intent (in) :: m_nh4       (ilga,leva,isaint)
   real,              intent (in) :: m_no3       (ilga,leva,isaint)
   real,              intent(out) :: g_h_no3     (ilga,leva,isaint)
   real,              intent(out) :: g_nh4_no3   (ilga,leva,isaint)
!
!  local variables
!
   real, parameter     :: ag = 0.511d0  !(gk/mole)**0.5
   real, parameter     :: gmin = 1.0d-05, gmax = 1.0d+05 !cap on activity coefficients
   integer             :: l,il,is
   real, parameter     :: ionmin = 1.0d-30  ! minimum allowable ionic concentrati
   real                :: fac, tc
   real                :: ttt, fgamma
   real, dimension(ilga,leva,isaint) :: g0_h_no3, g0_nh4_no3
   real, dimension(ilga,leva,isaint) :: f_nh4, f_h, f_no3
!
!  pitzer method binary activity coefficient parameters:
   real, parameter :: beta0_h_no3 = 0.1119d0
   real, parameter :: beta0_nh4_no3 = -0.0154d0
   real, parameter :: beta1_h_no3 = 0.3206d0
   real, parameter :: beta1_nh4_no3 = 0.1120d0
   real            :: b_h_no3
   real            :: b_nh4_no3
   real, parameter :: c_h_no3 = 0.0010d0 * 1.5d0
   real, parameter :: c_nh4_no3 = -0.00003d0 * 1.5d0
   real            :: m_hno3, m_nh4no3
!  kusik and meissner binary coefficient parameters:
   real, parameter :: q_nh4no3 = -1.15d0
   real, parameter :: q_hno3 = 2.6d0
   real            :: cfac, tfac
   real, parameter, dimension(63) :: pten = &
                              (/1.0d-31, 1.0d-30, 1.0d-29, 1.0d-28, 1.0d-27,  &
                                1.0d-26, 1.0d-25, 1.0d-24, 1.0d-23, 1.0d-22,  &
                                1.0d-21, 1.0d-20, 1.0d-19, 1.0d-18, 1.0d-17,  &
                                1.0d-16, 1.0d-15, 1.0d-14, 1.0d-13, 1.0d-12,  &
                                1.0d-11, 1.0d-10, 1.0d-09, 1.0d-08, 1.0d-07,  &
                                1.0d-06, 1.0d-05, 1.0d-04, 1.0d-03, 1.0d-02,  &
                                1.0d-01, 1.0d+00, 1.0d+01, 1.0d+02, 1.0d+03,  &
                                1.0d+04, 1.0d+05, 1.0d+06, 1.0d+07, 1.0d+08,  &
                                1.0d+09, 1.0d+10, 1.0d+11, 1.0d+12, 1.0d+13,  &
                                1.0d+14, 1.0d+15, 1.0d+16, 1.0d+17, 1.0d+18,  &
                                1.0d+19, 1.0d+20, 1.0d+21, 1.0d+22, 1.0d+23,  &
                                1.0d+24, 1.0d+25, 1.0d+26, 1.0d+27, 1.0d+28,  &
                                1.0d+29, 1.0d+30, 1.0d+31/)
                                 !
   real, parameter, dimension(14) :: pcoef1 = & ! Taylor series power coefficients
                        (/1.147074559772972471d-11, 1.60590438368216146d-10, &
                           2.08767569878680990d-09, 2.50521083854417188d-08, &
                           2.75573192239858907d-07, 2.75573192239858907d-06, &
                           2.48015873015873016d-05, 1.98412698412698413d-04, &
                           1.38888888888888889d-03, 8.33333333333333333d-03, &
                           4.16666666666666667d-02, 1.66666666666666667d-01, &
                           0.50000000000000000d0,   1.00000000000000000d0 /)
   real, parameter, dimension(14) :: pcoef2 = & ! Taylor series power coefficients
                        (/1.35086294762237060d-06,  8.21341253543939690d-06, &
                          4.63715166425722500d-05,  2.41666725544247160d-04, &
                          1.15449977899843590d-03,  5.01392883377544360d-03, &
                          1.95976946264785410d-02,  6.80893650744371080d-02, &
                          2.06995848696868180d-01,  5.39382929195581620d-01, &
                          1.17125514891226730d0,    2.03467859229347690d0,   &
                          2.65094905523919970d0,    2.30258509299404590d0/)
   real                :: fion, lnion, p_hno3, p_nh4no3,  &
                                  x_h_no3, x_nh4_no3, &
                                  y_no3_h, y_oh_h, y_no3_nh4, y_oh_nh4
   real                :: g_h_no3_p, g_nh4_no3_p, g_h_no3_r,      &
                                  g_nh4_no3_r, g_h_no3_v, g_nh4_no3_v
   real, dimension(ilga,leva,isaint) :: ion, sqion, m_oh
!
!----------------------------------------------------------------------
!Name      |Description                           |T  |Dimensions |In/|
!          |                                      |Y  |           |Out|
!          |                                      |P  |           |Loc|
!          |                                      |E  |           |cal|
!----------------------------------------------------------------------
! ag       | Debye-Huckel constant for activity   | R |           | L |
!          |coefficient; 0.511 (kg/mole)**.5      |   |           |   |
! b_h_no3  | Pitzer method "Bgamma12" parameter   | R |           | L |
!          |for binary activity coefficient       |   |           |   |
!          |calculation.  1=H, 2=NO3.  See        |   |           |   |
!          |formulae following Table 8, Kim et    |   |           |   |
!          |al.(1993).                            |   |           |   |
! b_nh4_no3| Pitzer method "Bgamma12" parameter   | R |           | L |
!          |for binary activity coefficient       |   |           |   |
!          |calculation.  1=NH4, 2=NO3.  See      |   |           |   |
!          |formulae following Table 8, Kim et    |   |           |   |
!          |al.(1993).                            |   |           |   |
! beta0_h_n| Pitzer method beta(0) HNO3 parameter | R |           | L |
!o3        |for binary activity coefficient       |   |           |   |
!          |calculation.  See Kim et al (1993)    |   |           |   |
!          |Table 8.                              |   |           |   |
! beta0_nh4| Pitzer method beta(0) NH4NO3         | R |           | L |
!_no3      |parameter for binary activity         |   |           |   |
!          |coefficient calculation.  See Kim et  |   |           |   |
!          |al (1993) Table 8.                    |   |           |   |
! beta1_h_n| Pitzer method beta(1) HNO3 parameter | R |           | L |
!o3        |for binary activity coefficient       |   |           |   |
!          |calculation.  See Kim et al (1993)    |   |           |   |
!          |Table 8.                              |   |           |   |
! beta1_nh4| Pitzer method beta(1) NH4NO3         | R |           | L |
!_no3      |parameter for binary activity         |   |           |   |
!          |coefficient calculation.  See Kim et  |   |           |   |
!          |al (1993) Table 8.                    |   |           |   |
! c_h_no3  | Pitzer method "Cgamma12" parameter   | R |           | L |
!          |for binary activity coefficient       |   |           |   |
!          |calculation.  1=H, 2=NO3.  See        |   |           |   |
!          |formulae following Table 8, Kim et    |   |           |   |
!          |al.(1993).                            |   |           |   |
! c_nh4_no3| Pitzer method "Cgamma12" parameter   | R |           | L |
!          |for binary activity coefficient       |   |           |   |
!          |calculation.  1=NH4, 2=NO3.  See      |   |           |   |
!          |formulae following Table 8, Kim et    |   |           |   |
!          |al.(1993).                            |   |           |   |
! f_h      | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient F1 (or F2) parameter (eqn |   |           |   |
!          |12, Kim et al., 1993). 1= H           |   |           |   |
! f_nh4    | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient F1 (or F2) parameter (eqn |   |           |   |
!          |12, Kim et al., 1993). 1= NH4         |   |           |   |
! f_no3    | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient F1 (or F2) parameter (eqn |   |           |   |
!          |12, Kim et al., 1993). 2=NO3          |   |           |   |
! f_oh     | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient F1 (or F2) parameter (eqn |   |           |   |
!          |12, Kim et al., 1993). 2=OH           |   |           |   |
! fac      | Pitzer method binary activity        | R |           | L |
!          |coefficient Bgamma12 factor; used in  |   |           |   |
!          |Bgamma12 calculation:  Table 8, Kim   |   |           |   |
!          |et al. (1993).                        |   |           |   |
! fgamma   | Pitzer binary activity coefficient   | R | ilga,leva | L |
!          |f(gamma) parameter, Table 8, Kim et   |   |           |   |
!          |al (1993).                            |   |           |   |
! g_h_no3  | Activity coefficient of HNO3.        | R | ilga,leva | O |
! g_h_oh   | Activity coefficient of water.       | R | ilga,leva | O |
! g_nh4_no3| Activity coefficient of NH4NO3.      | R | ilga,leva | O |
! g_nh4_oh | Activity coefficient of NH4OH.       | R |           | O |
! g0_h_no3 | Binary activity coefficient for      | R | ilga,leva | L |
!          |HNO3.                                 |   |           |   |
! g0_nh4_no| Binary activity coefficient for      | R | ilga,leva | L |
!3         |NH4NO3.                               |   |           |   |
! i        | Loop index.                          | I |           | L |
! ion      | Ionic strength of solution; 0.5*sum  | R | ilga,leva | L |
!          |of {molalities*square of number of    |   |           |   |
!          |unit charges) for each ion.           |   |           |   |
! m_h      | Molality (moles/kg H2O) of H+.       | R | ilga,leva | I |
! m_hno3   | Molality of HNO3 required to match   | R |           | L |
!          |the ionic strength of the current     |   |           |   |
!          |mixture.                              |   |           |   |
! m_nh4    | Molality (moles/kg H2O) of NH4+.     | R | ilga,leva | I |
! m_nh4no3 | Molality of NH4NO3 required to match | R |           | L |
!          |the ionic strength of the current     |   |           |   |
!          |mixture.                              |   |           |   |
! m_no3    | Molality (moles/kg H2O) of NO3-.     | R | ilga,leva | I |
! m_oh     | Molality of (moles/kg H2O) OH-.      | R | ilga,leva | I |
! method   | Method to use for binary activity    | C | C*20      | I |
!          |coefficient calculation.  Current     |   |           |   |
!          |choices are "Pitzer" and "KM" (for    |   |           |   |
!          |Kusik and Meissner).                  |   |           |   |
! ilga,leva| Number of gridpoints for which       | I |           | I |
!          |activity coefficients are desired.    |   |           |   |
!
!  The conditions for which this case is called are as follows:
!       TA/TS < 1, rh < drh_ambis
!  -----------------------------------------------------------------
! q_hno3   | Kusik and Meissner binary activity   | R |           | L |
!          |coefficient q parameter for HNO3.     |   |           |   |
!          |Table 10, Kim et al.(1993).           |   |           |   |
! q_nh4no3 | Kusik and Meissner binary activity   | R |           | L |
!          |coefficient q parameter for NH4NO3.   |   |           |   |
!          |Table 10, Kim et al.(1993).           |   |           |   |
! sqion    | Square root of ionic strength (see   | R | ilga,leva | L |
!          |"ion").                               |   |           |   |
! x_h_no3  | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient X12 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=H, 2=NO3         |   |           |   |
! x_h_oh   | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient X12 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=H, 2=OH          |   |           |   |
! x_nh4_no3| Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient X12 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=NH4, 2=NO3       |   |           |   |
! x_nh4_oh | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient X12 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=NH4, 2=OH        |   |           |   |
! y_no3_h  | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient Y21 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=H, 2=NO3         |   |           |   |
! y_no3_nh4| Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient Y21 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=NH4, 2=NO3       |   |           |   |
! y_oh_h   | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient Y21 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=H, 2=OH          |   |           |   |
! y_oh_nh4 | Bromley multicomponent activity      | R | ilga,leva | L |
!          |coefficient Y21 parameter (eqn 12,    |   |           |   |
!          |Kim et al., 1993). 1=NH4, 2=OH        |   |           |   |
!----------------------------------------------------------------------
!
!  First, calculate the ionic strength, and fgamma:
!  Note:  the value of m_oh input here is actually oh*gamma(oh)*gamma(h);
!  the actual value of [OH] can't be determined from the system of
!  equations used for NO3-NH4.  It will be assumed to be zero
!  here, but, if other OH containing salts are added to the system
!  at some later date, these could be used to determine the OH
!  concentration.
!IBM* UNROLL(8)
   do l=1,leva
     do il=1,ilga
       m_oh(il,l,:) = ionmin
!
!  Note:  minimum values of H, NO3 and NH4
!  all assumed to be ionmin here.  The routine is sometimes
!  called for dry aerosols; this adjustment is necessary to
!  prevent the ionic concentration from going to infinity
!  in these cases.

       ion(il,l,:) = 0.5d0 * ( max(m_h(il,l,:), ionmin) + max(m_no3(il,l,:), ionmin) +  &
                          max(m_oh(il,l,:), ionmin) + max(m_nh4(il,l,:), ionmin))
       sqion(il,l,:) = sqrt(ion(il,l,:))
     end do
   end do

   if (hetv_activity_method == 'Pitzer') then

!  Pitzer's method binary activity coefficients:
!  Calculate B values for all possible ion combinations:

      do is=1,isaint
        do l=1,leva
          do il=1,ilga
!  (eq 17)
            fgamma = -0.392d0 * (sqion(il,l,is) / (1.0d0 + 1.2d0 * sqion(il,l,is)) +        &
                       1.666666666666667D0 * log(1.0d0 + 1.2d0 * sqion(il,l,is)))
            fac = (1.0d0 - exp(-2.0d0 * sqion(il,l,is))*(1.0d0 + 2.0d0 * ( sqion(il,l,is)-ion(il,l,is)))) &
                    / (4.0d0 * ion(il,l,is))
!  (eq 18)
            b_h_no3 = 2.0d0 * (beta0_h_no3 +  beta1_h_no3 * fac)
            b_nh4_no3 = 2.0d0 * (beta0_nh4_no3 +  beta1_nh4_no3 * fac)
            m_hno3 = ion(il,l,is)
            m_nh4no3 = ion(il,l,is)
!  (eq 16)  Pitzer's method binary activity coefficients
            g0_h_no3(il,l,is) = exp(fgamma + m_hno3 * (b_h_no3 + m_hno3 *  c_h_no3))
            g0_nh4_no3(il,l,is) = exp(fgamma + m_nh4no3 * (b_nh4_no3 + m_nh4no3 *c_nh4_no3))
          end do
        end do
      end do
   end if

!  Kusik and Meissner Method:

   if (hetv_activity_method == 'KM') then

!  Generate base 10 log part of Gamma0 functions:

!IBM* UNROLL(8)
      do is=1,isaint
        do l=1,leva
          do il=1,ilga
            fion = 1.0d0 + 0.1d0 * ion(il,l,is)
            lnion = log(fion)

!  Determine residual power for series approximation:
!  Note that in some cases this will (later) require
!  inverting the power portion of the formula.

            p_hno3 = lnion * 0.4d0
            p_hno3 = (1.0d0 + 0.581d0 * (fion * fion * fion /                &
                  ((((((((((((((pcoef1(1)  * p_hno3 + pcoef1(2))  * p_hno3   &
                             + pcoef1(3))  * p_hno3 + pcoef1(4))  * p_hno3   &
                             + pcoef1(5))  * p_hno3 + pcoef1(6))  * p_hno3   &
                             + pcoef1(7))  * p_hno3 + pcoef1(8))  * p_hno3   &
                             + pcoef1(9))  * p_hno3 + pcoef1(10)) * p_hno3   &
                             + pcoef1(11)) * p_hno3 + pcoef1(12)) * p_hno3   &
                             + pcoef1(13)) * p_hno3 + pcoef1(14)) * p_hno3   &
                             + 1.0d0) - 1.0d0))
            p_hno3    = min(max(1.0d-32, p_hno3),    1.0d+32)
!
            p_nh4no3 = lnion * 0.15d0
            p_nh4no3 = (1.0d0 + 0.82475d0 * (1.0d0 / fion /                  &
             ((((((((((((((pcoef1(1)  * p_nh4no3  + pcoef1(2))  * p_nh4no3   &
                        + pcoef1(3))  * p_nh4no3  + pcoef1(4))  * p_nh4no3   &
                        + pcoef1(5))  * p_nh4no3  + pcoef1(6))  * p_nh4no3   &
                        + pcoef1(7))  * p_nh4no3  + pcoef1(8))  * p_nh4no3   &
                        + pcoef1(9))  * p_nh4no3  + pcoef1(10)) * p_nh4no3   &
                        + pcoef1(11)) * p_nh4no3  + pcoef1(12)) * p_nh4no3   &
                        + pcoef1(13)) * p_nh4no3  + pcoef1(14)) * p_nh4no3   &
                        + 1.0d0) - 1.0d0))
            p_nh4no3  = min(max(1.0d-32, p_nh4no3),  1.0d+32)
!

!  Calculate log10(Gamma*), pg 167, Kim, Seinfeld and Saxena, 1993:
            fion = exp(-0.023d0 * ion(il,l,is) * ion(il,l,is) * ion(il,l,is))
            g0_h_no3(il,l,is) = (-0.5107d0 * sqion(il,l,is) / (1.0d0 +          &
                         (1.0d0 + 0.055d0 * q_hno3 * fion) * sqion(il,l,is)))
            g0_nh4_no3(il,l,is) = (-0.5107d0 * sqion(il,l,is) / (1.0d0 +        &
                         (1.0d0 + 0.055d0 * q_nh4no3 * fion) * sqion(il,l,is)))
!
            g0_h_no3(il,l,is)    = g0_h_no3(il,l,is)    + log10(p_hno3)
            g0_nh4_no3(il,l,is)  = g0_nh4_no3(il,l,is)  + log10(p_nh4no3)

!  Correct Gamma0 at 25C to the value at the gridpoint temperature:
!  base 10 log of correction factor:

            tc =   t(il,l) - 273.15d0
            cfac = ((5.0D-03 * tc - 0.125D0) *  &
                 (3.9D-02 * ion(il,l,is) ** 0.92 - 0.41D0 * sqion(il,l,is) / (1.0D0 + sqion(il,l,is))))
            tfac = 1.125D0 - 5D-03 * tc
            g0_h_no3(il,l,is)    = cfac + tfac * g0_h_no3(il,l,is)
            g0_nh4_no3(il,l,is)  = cfac + tfac * g0_nh4_no3(il,l,is)
          end do
        end do
      end do
   end if

!  (eq 14, 15) X and Y factors
   do is=1,isaint
     do l=1,leva
       do il=1,ilga
         ttt = 1.0d0 / ion(il,l,is)
         x_h_no3 = max(m_h(il,l,is), ionmin) * ttt
         y_no3_h = max(m_no3(il,l,is), ionmin) * ttt
!         x_h_oh = max(m_h(il,l,is), ionmin) * ttt
         y_oh_h = max(m_oh(il,l,is), ionmin) * ttt
         x_nh4_no3 = max(m_nh4(il,l,is), ionmin) * ttt
         y_no3_nh4 = max(m_no3(il,l,is), ionmin) * ttt
!         x_nh4_oh = max(m_nh4(il,l,is), ionmin) * ttt
         y_oh_nh4 = max(m_oh(il,l,is), ionmin) * ttt
!
!  Cations (F1's of Pilinis and Seinfeld):
!  Note:  g0_nh4_oh and g_h_oh are both 1.0, so
!  their log10 is zero, dropping one of the terms
!  of the summation.
         ttt = 1.0D0 / (1.0D0 + sqion(il,l,is))
         f_nh4(il,l,is) = y_no3_nh4 * (g0_nh4_no3(il,l,is)) + ag * sqion(il,l,is) * ttt *       &
               (y_no3_nh4 + y_oh_nh4)

         f_h(il,l,is) = y_no3_h * (g0_h_no3(il,l,is)) + ag * sqion(il,l,is) * ttt *           &
               (y_no3_h + y_oh_h)

!  Anions (F2's of Pilinis and Seinfeld):
         f_no3(il,l,is) = x_h_no3 * (g0_h_no3(il,l,is)) + x_nh4_no3 * (g0_nh4_no3(il,l,is))          &
               + ag * sqion(il,l,is) * ttt * (x_h_no3 + x_nh4_no3)
       end do
     end do
   end do
!
   do is=1,isaint
     do l=1,leva
       do il=1,ilga
         ttt = -ag * sqion(il,l,is) / (1.0d0 + sqion(il,l,is))
!  H+, NO3-:
         g_h_no3(il,l,is) = ttt + 0.5d0 * (f_h(il,l,is) + f_no3(il,l,is))
!  NH4+, NO3-:
         g_nh4_no3(il,l,is) = ttt + 0.5d0 * (f_nh4(il,l,is) + f_no3(il,l,is))
!
!  H+, NO3-:
         g_h_no3(il,l,is) = min(max(g_h_no3(il,l,is), -30.0d0), 30.0d0)
!  NH4+, NO3-:
         g_nh4_no3(il,l,is) = min(max(g_nh4_no3(il,l,is), -30.0d0), 30.0d0)
!
!  H+, NO3-:
         g_h_no3_p = dble(int(g_h_no3(il,l,is)))
         g_h_no3_r = g_h_no3(il,l,is) - g_h_no3_p
         g_h_no3_v = sign(1.0e0, g_h_no3_r) * 0.5e0 *  &
                  (1.0e0 + sign(1.0e0, (g_h_no3_r * g_h_no3_r - 0.25e0)))
         g_h_no3_p = g_h_no3_p + g_h_no3_v
         g_h_no3_r = g_h_no3_r - g_h_no3_v
         g_h_no3(il,l,is) = pten(int(g_h_no3_p) + 32) *                    &
          ((((((((((((((pcoef2(1)  * g_h_no3_r + pcoef2(2))  * g_h_no3_r   &
                     + pcoef2(3))  * g_h_no3_r + pcoef2(4))  * g_h_no3_r   &
                     + pcoef2(5))  * g_h_no3_r + pcoef2(6))  * g_h_no3_r   &
                     + pcoef2(7))  * g_h_no3_r + pcoef2(8))  * g_h_no3_r   &
                     + pcoef2(9))  * g_h_no3_r + pcoef2(10)) * g_h_no3_r   &
                     + pcoef2(11)) * g_h_no3_r + pcoef2(12)) * g_h_no3_r   &
                     + pcoef2(13)) * g_h_no3_r + pcoef2(14)) * g_h_no3_r   &
                     + 1.0d0)
         g_h_no3(il,l,is) = min(gmax, max(gmin, g_h_no3(il,l,is)))
!
!  NH4+, NO3-:                                              APPEND MODE
         g_nh4_no3_p = dble(int(g_nh4_no3(il,l,is)))
         g_nh4_no3_r = g_nh4_no3(il,l,is) - g_nh4_no3_p
         g_nh4_no3_v = sign(1.0e0, g_nh4_no3_r) * 0.5e0 *  &
              (1.0e0 + sign(1.0e0, (g_nh4_no3_r * g_nh4_no3_r - 0.25e0)))
         g_nh4_no3_p = g_nh4_no3_p + g_nh4_no3_v
         g_nh4_no3_r = g_nh4_no3_r - g_nh4_no3_v
         g_nh4_no3(il,l,is) = pten(int(g_nh4_no3_p) + 32) *                &
       ((((((((((((((pcoef2(1)   * g_nh4_no3_r + pcoef2(2))  * g_nh4_no3_r &
                   + pcoef2(3))  * g_nh4_no3_r + pcoef2(4))  * g_nh4_no3_r &
                   + pcoef2(5))  * g_nh4_no3_r + pcoef2(6))  * g_nh4_no3_r &
                   + pcoef2(7))  * g_nh4_no3_r + pcoef2(8))  * g_nh4_no3_r &
                   + pcoef2(9))  * g_nh4_no3_r + pcoef2(10)) * g_nh4_no3_r &
                   + pcoef2(11)) * g_nh4_no3_r + pcoef2(12)) * g_nh4_no3_r &
                   + pcoef2(13)) * g_nh4_no3_r + pcoef2(14)) * g_nh4_no3_r &
                   + 1.0d0)
         g_nh4_no3(il,l,is) = min(gmax, max(gmin, g_nh4_no3(il,l,is)))
       end do
     end do
   end do
!
   return
end subroutine ammnit_activity
