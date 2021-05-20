!>    \file
!>    \brief Calculation of optical properties for sea salt aerosol
!>           based on wet SSALT concentration, with log norm distribution
!!
!!    @authors K. von Salzen, J. Li, and X. Ma
!
!-----------------------------------------------------------------------
subroutine ssaltaerop(exta, exoma, exomga, fa, absa, exta055, &
                            exta086, ssa055, rhin, aload, re, ve, &
                            il1, il2, ilg, lay)
  !
  use rdmod, only : nbs,nhs,sabst2,sextt2,sgt2
  !
  implicit none
  !
  real, dimension(ilg,lay,nbs) :: exta !< Extinction Coefficient * ALOAD
  real, dimension(ilg,lay,nbs) :: exoma !< EXTA Times Single Scattering Albedo
  real, dimension(ilg,lay,nbs) :: exomga !< EXOMA Times Asymmetry Factor
  real, dimension(ilg,lay,nbs) :: fa !< Square Of Asymmetry Factor
  real, dimension(ilg,lay,nbl) :: absa !< Absorption Coefficient * Albedo
  real, dimension(ilg,lay) :: exta055 !< Extinction Coefficient At 0.55 um * ALOAD
  real, dimension(ilg,lay) :: exta086 !< Extinction Coefficient At 0.865 um * ALOAD
  real, dimension(ilg,lay) :: ssa055 !< Single Scattering Albedo At 0.55 um
  real, dimension(ilg,lay) :: rhin !< Input relative humidity
  real, dimension(ilg,lay) :: aload !< Sea Salt Aerosol Mass Ratio For Each Layer (Kg/Kg)
  real, dimension(ilg,lay) :: re !< Effective Radius
  real, dimension(ilg,lay) :: ve !< Effective Variance
  integer, intent(in) :: ilg !< Number of grid points in the horizontal direction
  integer, intent(in) :: lay !< Number of grid points in the vertical direction
  integer, intent(in) :: il1 !<
  integer, intent(in) :: il2 !<
  !
  real, dimension(ilg,lay) :: ga055 !<
  real, dimension(ilg,lay) :: rh !<
  real, dimension(ilg,lay) :: fr1 !<
  real, dimension(ilg,lay) :: fr2 !<
  real, dimension(ilg,lay) :: sload !<
  real, dimension(nbs) :: sexta !<
  real, dimension(nbs) :: somga !<
  real, dimension(nbs) :: sga !<
  real, dimension(nbl) :: sabsa !<
  real, dimension(2) :: th !<
  real, dimension(2) :: tr !<
  real, dimension(2) :: tv !<
  real :: sext(6) !<
  real :: somg(5) !<
  real :: sg(5) !<
  real :: sabs(9) !<
  real :: rhnode(nhs) !<
  real :: renode(nrs) !<
  real :: venode(nvs) !<
  !
  data rhnode  /0.1, 0.5, 0.75, 0.85, 0.9, 0.93, 0.95, 0.96, 0.97, &
                    0.98, 0.99/
  data renode  /0.7, 1.7, 2.7, 3.7, 4.7, 5.7/
  data venode  /0.4, 0.6, 0.8/
  !
  !----------------------------------------------------------------------
  !     factor 10000, because the unit of specific extinction for aerosol
  !     is m^2/gram, while for gas is cm^2/gram, in raddriv the same dp
  !     (air density * layer thickness) is used for both gas and aerosol.
  !     aload is dry loading in unit g(aerosol) / g(air).
  !----------------------------------------------------------------------
  !
  do k = 1, lay
    do i = il1, il2
      if (aload(i,k) > 1.e-12) then
        !
        sload(i,k)      =  10000. * aload(i,k)
        rh(i,k)         =  max(min (rhin(i,k), 0.95), 0.1)
        re(i,k)         =  max(min (re(i,k), 5.7), 0.7)
        ve(i,k)         =  max(min (ve(i,k), 0.8), 0.4)
        !
        ih              =  mvidx(rhnode, nhs, rh(i,k))
        ir              =  mvidx(renode, nrs, re(i,k))
        iv              =  mvidx(venode, nvs, ve(i,k))
        !
        th(2)           = (rh(i,k) - rhnode(ih)) / &
                          (rhnode(ih+1) - rhnode(ih))
        th(1)           =  1.0 - th(2)
        tr(2)           = (re(i,k) - renode(ir)) / &
                          (renode(ir+1) - renode(ir))
        tr(1)           =  1.0 - tr(2)
        tv(2)           = (ve(i,k) - venode(iv)) / &
                          (venode(iv+1) - venode(iv))
        tv(1)           =  1.0 - tv(2)
        !
        do j = 1, nbs
          sexta(j)      =  0.0
          somga(j)      =  0.0
          sga(j)        =  0.0
        end do
        sexta055        =  0.0
        sexta086        =  0.0
        somga055        =  0.0
        sga055          =  0.0
        !
        do j = 1, nbl
          sabsa(j)      =  0.0
        end do
        !
        do ihh      =  ih, ih + 1
          do irr      =  ir, ir + 1
            do ivv      =  iv, iv + 1
              !
              irec          = (ihh - 1) * nrs * nvs + &
                          (irr - 1) * nvs + iv
              !
              sext=sextt2(irec,:)
              somg=somgt2(irec,:)
              sg=sgt2(irec,:)
              sabs=sabst2(irec,:)
              !
              wtt           =  th(ihh - ih + 1) * tr(irr - ir + 1) * &
                          tv(ivv - iv + 1)
              !
              do j = 1, nbs
                sexta(j)    =  sexta(j) + sext(j) * wtt
                somga(j)    =  somga(j) + somg(j) * wtt
                sga(j)      =  sga(j) + sg(j) * wtt
              end do
              sexta055    =  sexta055 + sext(5) * wtt
              sexta086    =  sexta086 + sext(6) * wtt
              somga055    =  somga055 + somg(5) * wtt
              sga055      =  sga055   + sg(5) * wtt
              !
              do j = 1, nbl
                sabsa(j)    =  sabsa(j) + sabs(j) * wtt
              end do
              !
            end do
          end do
        end do ! loop 100
        !
        !----------------------------------------------------------------------
        !     the results of exta, exoma, exomga, fa, absa are accumulated
        !     with dust & ssalt calculated in other subroutines
        !----------------------------------------------------------------------
        !
        do j = 1, nbs
          extload       =  sexta(j) * sload(i,k)
          exta(i,k,j)   =  exta(i,k,j) + extload
          extomload     =  extload * somga(j)
          exoma(i,k,j)  =  exoma(i,k,j) + extomload
          extomgload    =  extomload * sga(j)
          exomga(i,k,j) =  exomga(i,k,j) + extomgload
          fa(i,k,j)     =  fa(i,k,j) + extomgload * sga(j)
        end do
        exta055(i,k)  =  sexta055
        ssa055(i,k)   =  somga055
        ga055(i,k)    =  sga055
        exta086(i,k)  =  sexta086
        !
        do j = 1, nbl
          absa(i,k,j)   =  absa(i,k,j) + sabsa(j) * sload(i,k)
        end do
        !
      else
        exta055(i,k)  =  0.0
        ssa055(i,k)   =  0.0
        ga055(i,k)    =  0.0
        exta086(i,k)  =  0.0
      end if
    end do
  end do ! loop 200
  !
  return
end subroutine ssaltaerop
!
!>    \file
!!    \subsection ssec_details Details
!!    Variable details:
!!    | Name        | Details                                                  |
!!    |:------------|:---------------------------------------------------------|
!!    | EXTA        | EXTINCTION COEFFICIENT * ALOAD|
!!    | EXOMA       | EXTA TIMES SINGLE SCATTERING ALBEDO|
!!    | EXOMGA      | EXOMA TIMES ASYMMETRY FACTOR|
!!    | FA          | SQUARE OF ASYMMETRY FACTOR|
!!    | ABSA        | ABSORPTION COEFFICIENT * ALBEDO|
!!    | EXTA055     | EXTINCTION COEFFICIENT AT 0.55 UM * ALOAD|
!!    | EXTA086     | EXTINCTION COEFFICIENT AT 0.865 UM * ALOAD|
!!    | SSA055      | SINGLE SCATTERING ALBEDO AT 0.55 UM|
!!    | GA055       | ASYMMETRY FACTOR AT 0.55 UM|
!!    | RHIN        | INPUT RELATIVE HUMIDITY|
!!    | ALOAD       | SEA SALT AEROSOL MASS RATIO FOR EACH LAYER (KG/KG)|
!!    | RE          | EFFECTIVE RADIUS|
!!    | RH          | RELATIVE HUMIDITY|
!!    | SEXT        | FIRST 4 ARE RESULTS FOR 4 SOLAR BANDS, THE FIFTH IS FOR 0.55 UM, THE LAST IS FOR 0.865 UM|
!!    | SOMG/SG     | FOR 4 ARE FOR 4 SOLAR BANDS, THE LAST FOR 0.55 UM|
!!    | SABS        | FIRST 9 ARE RESULTS FOR 9 LW BANDS|
