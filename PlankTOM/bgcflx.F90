module bgcflx
  implicit none(type, external)
  private
  public :: calculate_fluxes
contains
  subroutine calculate_fluxes(Kbb, Krhs)

    ! begin-doc
      !!======================================================================
      !!                       ***  ROUTINE bgcflx  ***
      !!
      !! TOP : PlankTOM ecosystem model
      !!
      !!======================================================================
      !!
      !! NEMO/TOP 5.0, NEMO Consortium (2024)
      !! Software governed by the CeCILL license (see ./LICENSE)
      !!
      !!----------------------------------------------------------------------
      !!
      !!   'key_trc_piic'   :  addtional tracer with pre-industrical DIC
      !!   'key_trc_n2o'    :  calculates N2O fluxes
      !!   'key_trc_ch4'    :  calculates CH4 fluxes
      !!   'key_trc_cfc11'  :  includes the CFC11 fluxes
      !!   'key_trc_dms'    :  includes the DMS cycles and fluxes
      !!
      !!----------------------------------------------------------------------
      !!
      !!   Purpose     :  calculates the gas exchange and chemistry at sea surface
      !!
      !!   Method      :  solving system of two non-linear simultaneous equations for
      !!                  [H2CO2] and [H+]
      !!
      !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
      !!                  https://zenodo.org/records/17909807
      !!
      !!                  Broecker, W.S., and T.-H. Pend (1982) Tracers in the sea.
      !!                  Eldigio press, Lamont-Doherty Geological Observatory,
      !!                  Palisades, N.Y., 690 PP..
      !!
      !!                  Mook, W.G. (1986), 13C in atmospheric CO2.
      !!                  Netherlands Journal of Sea Research, 20(2/3): 211-223.
      !!
      !!                  Scarborough, J. (1958) Numerical Mathematical Analysis.
      !!                  Oxford University Press, London, 4TH ED., 576 PP..
      !!
      !!                  Wanninkhof, R. (2014) doi:10.4319/lom.2014.12.351
      !!                  Limnology and Oceanography: Methods, 12: 351-362
      !!
      !!                  Sarmiento, J. L., (1992) doi.org:10.1029/91JC02849
      !!                  A perturbation simulation of CO2 uptake in an ocean
      !!                  general circulation model. JGR: Oceans 97.C3 (1992): 3621-3645.
      !!----------------------------------------------------------------------
      !!
      !!    VARIABLE        TYPE          PURPOSE
      !!    --------        ------        --------
      !!
      !!    *NYEAR*         INTEGER       counts timesteps (years) of integration
      !!    alka            REAL          actual [ALK] [EQV/L]
      !!    akb             REAL          1.0_wp dissoc. constant of boric acid
      !!    krorr           INTEGER       counts iterations in Newton-Rahpson algorithm
      !!    ct1             REAL          actual value of inorganic C
      !!    x1              REAL          [H+] expressed as sqrt(AK1*AK2)/[H+]
      !!    zpa             REAL          atmospheric pco2 [ppm]
      !!    fld             REAL          [CO2] flux atmosphere -> ocean in [mol/m2/s]
      !!    flu             REAL          [CO2] flux ocean -> atmosphere in [mol/m2/s]
      !!    relw13          REAL          ratio [sum((13C)O2)]/[sum((12C)O2)] in surface layer
      !!    rela13          REAL          ratio [sum((13C)O2)]/[sum((12C)O2)] in the atmosphere
      !!
      !!---------------------------------------------------------------------
    ! end-doc

    ! parameters and commons
    !   USE trc                !  TOP variables
    use trp_trc, only: tr  !  passive tracers
    !  sms trends
    use par_planktom, only: jpn2s, jpoxy, jptal, jpdic
    use sms_planktom, only: pco2, fld, flu, h2co3, tsnche, kgwanin, zkgco2, zkgo2, zkgcfc11, &
                            temzer, qcumul, ncf_fill, cflx, dpco2, flu16, borat, hi, &
                            akw3, akb3, ak23, ak13, rfact, chemc, atcox, pco2at, yrcfc

#if defined key_trc_atmco2
    use sms_planktom, only: pn2oat, pch4at, sipcfc
#endif

#if defined key_trc_dms
    use sms_planktom, only: zkgdms, fludms
    use par_planktom, only: jpdms
#endif

#if defined key_trc_ch4
    use sms_planktom, only: fluch1, fluch2, fluch3, fluch4, fluch5, fluch6, fluch7, fluch8, &
                            fluch9, fluch10, fluch11, fluch12, fluch13, fluch14, fluch15, fluch16, &
                            fluch17, fluch18, fluch19, fluch20, fluch21, fluch22, fluch23, &
                            fluch24, fluch25, dpch4, zkgch4
    use par_planktom, only: jpch1, jpch2, jpch3, jpch4, jpch5, jpch6, jpch7, jpch8, jpch9, &
                            jpch10, jpch11, jpch12, jpch13, jpch14, jpch15, jpch16, jpch17, &
                            jpch18, jpch19, jpch20, jpch21, jpch22, jpch23, jpch24, jpch25
#endif

#if defined key_trc_piic
    use sms_planktom, only: pihi, pih2co3
    use par_planktom, only: jppiic
#endif

#if defined key_trc_n2o
    use sms_planktom, only: dpn2s, flun2s, zkgn2o
#endif

    use oce_trc, only: ndastp, ntsi, ntsj, ntei, ntej, wndm, fr_i, tmask, e1t, e2t, wp
    use dom_oce, only: e3t_3d

    use utils, only: polynomial
    use output, only: is_output, output_variable

    ! local variables
    integer, intent(in) :: Kbb, Krhs
    integer :: ji, jj
    integer :: krorr, yearrc
    real(wp) :: ttc, ttc2, ttc3, ttc4, ws
    real(wp) :: za, zpa, zvapor, ztkel, oxy16
    real(wp) :: ah2, alka, bot, ct1, zph
    real(wp) :: schmico2, schmio2, schmidms
# if defined key_trc_piic
    real(wp) :: piza, piph, piah2, piic
# endif
# if defined key_trc_n2o
    real(wp) :: schmin2o
# endif
# if defined key_trc_ch4
    real(wp) :: schmich4
# endif
# if defined key_trc_cfc11
    real(wp) :: schmicfc11, pcfc11, hemisp
# endif

#  include "domzgr_substitute.h90"

    ! Configuration of the min and max values for sea surface temperature
    ! Wanninkhof (2014) requires sea surface temperature
    ! in range -2 to 40 degrees Celsius

    != unit(C) :: ttc_min, ttc_max
    real(wp), parameter :: ttc_min = -2.0_wp
    real(wp), parameter :: ttc_max = 40.0_wp

    != unit(cm/h s**2/m**2) :: gas_transfer_coeff
    real(wp), parameter :: gas_transfer_coeff = 0.251_wp

    ! Coeffecients for a least squares fourth-order polynomial fit of Schmidt
    ! number versus temperature of seawater (35 g/kg salinity, 0 dbar pressure)
    ! at temperatures from -2C to 40C. Table 1 Wanninkhof (2014)
    integer, parameter :: cz = 5

    real(wp), parameter :: schmidt_coefficients_co2(cz) = &
                           [2116.8_wp, -136.25_wp, 4.7353_wp, -0.092307_wp, 0.0007555_wp]

    real(wp), parameter :: schmidt_coefficients_o2(cz) = &
                           [1920.4_wp, -135.6_wp, 5.2122_wp, -0.10939_wp, 0.00093777_wp]

    real(wp), parameter :: schmidt_coefficients_dms(cz) = &
                           [2855.7_wp, -177.63_wp, 6.0438_wp, -0.11645_wp, 0.00094743_wp]

    real(wp), parameter :: schmidt_coefficients_n2o(cz) = &
                           [2356.2_wp, -166.38_wp, 6.3952_wp, -0.13422_wp, 0.0011506_wp]

    real(wp), parameter :: schmidt_coefficients_ch4(cz) = &
                           [2101.0_wp, -131.0_wp, 4.4931_wp, -0.08676_wp, 0.00070663_wp]

    real(wp), parameter :: schmidt_coefficients_cfc11(cz) = &
                           [3579.2_wp, -222.63_wp, 7.5749_wp, -0.14595_wp, 0.0011874_wp]

    ! Schmidt number base value for CO2 at 20C and 35 g/kg salinity
    real(wp), parameter :: schmidt_base = 660.0_wp

    ! Coefficients for the Sarmiento et al. (1992) equation to estimate the
    ! partial pressure of CO2 in the atmosphere, corrected for water vapor
    ! fraction. These coefficients are empirically derived and used in the
    ! calculation of zpa.
    real(wp), parameter :: sarmiento_coeff(3) = [20.1050_wp, 0.0097982_wp, 6163.10_wp]

    ! Initialisation of variables
    ! ----------------------------

    dpco2 = 0.0
    pco2 = 0.0
    cflx = 0.0
    flu16 = 0.0
# if defined key_trc_dms
    fludms = 0.0
# endif
    fld = 0.0
    flu = 0.0

    za = 0.0
    zph = 0.0
    ah2 = 0.0
      !!
      !! ------------------------------------------------------------
      !! Calculate surface chemistry (pCO2 AND [H+] in surface layer)
      !! ------------------------------------------------------------
      !!
    yearrc = ndastp/10000 - int(yrcfc(1)) + 1  !  1 record per year in atmco2cfc.dat
    do jj = ntsj, ntej
      do ji = ntsi, ntei

        ! total borate
        bot = borat(ji, jj, 1)
        ct1 = tr(ji, jj, 1, jpdic, Kbb)
        alka = tr(ji, jj, 1, jptal, Kbb)
        zph = max(hi(ji, jj, 1), 1.0e-10_wp)
# if defined key_trc_piic
        piic = tr(ji, jj, 1, jppiic, Kbb)
        piph = max(pihi(ji, jj, 1), 1.0e-10_wp)
# endif

        ! calculate [alk]([CO3--], [HCO3-])
        do krorr = 1, 15
          za = alka - (akw3(ji, jj, 1)/zph - zph + bot/(1.0_wp + zph/akb3(ji, jj, 1)))

          ! calculate [H+] AND [H2CO3]

          ah2 = &
            sqrt((ct1 - za)**2 &
                 + 4*(za*ak23(ji, jj, 1)/ak13(ji, jj, 1))*(2*ct1 - za))

          zph = 0.5_wp*ak13(ji, jj, 1)/za*((ct1 - za) + ah2)
# if defined key_trc_piic

          piza = alka &
                 - (akw3(ji, jj, 1)/piph - piph + bot/(1.0_wp + piph/akb3(ji, jj, 1)))

          piah2 = &
            sqrt((piic - piza)**2 &
                 + 4*(piza*ak23(ji, jj, 1)/ak13(ji, jj, 1))*(2*piic - piza))

          piph = 0.5_wp*ak13(ji, jj, 1)/piza*((piic - piza) + piah2)
# endif
        end do

        hi(ji, jj, 1) = zph
        h2co3(ji, jj) = (2*ct1 - za)/(2 + ak13(ji, jj, 1)/zph)

# if defined key_trc_piic
        pihi(ji, jj, 1) = piph
        pih2co3(ji, jj) = (2*piic - piza)/(2 + ak13(ji, jj, 1)/piph)
# endif
      end do
    end do
      !!
      !! --------------
      !! Compute fluxes
      !! --------------
      !!
    ! Compute gas exchange coefficients
    ! ---------------------------------

    do jj = ntsj, ntej
      do ji = ntsi, ntei
        ! Clamp sea surface temperature to the defined range
        ttc = max(ttc_min, min(ttc_max, tsnche(ji, jj, 1, 1)))
        ttc2 = ttc**2
        ttc3 = ttc**3
        ttc4 = ttc**4

        ! use wind speed in m/s
        ws = wndm(ji, jj)

        ! this is Wanninkhof (2014) equation 12, in cm/h
        kgwanin(ji, jj) = gas_transfer_coeff*ws*ws

        ! convert from cm/h to m/s and apply ice cover
        kgwanin(ji, jj) = kgwanin(ji, jj)/100.0_wp/3600.0_wp*(1 - fr_i(ji, jj))

        ! Compute Schmidt number for CO2 (Wanninkhof 2014)
        ! ------------------------------------------------

        schmico2 = polynomial(ttc, schmidt_coefficients_co2)
        zkgco2(ji, jj) = kgwanin(ji, jj)*sqrt(schmidt_base/schmico2)

        ! Compute Schmidt number for O2 (Wanninkhof 2014)
        ! -----------------------------------------------

        schmio2 = polynomial(ttc, schmidt_coefficients_o2)
        zkgo2(ji, jj) = kgwanin(ji, jj)*sqrt(schmidt_base/schmio2)

# if defined key_trc_dms

        ! Compute Schmidt number for DMS (Wanninkhof 2014)
        ! ------------------------------------------------

        schmidms = polynomial(ttc, schmidt_coefficients_dms)
        zkgdms(ji, jj) = kgwanin(ji, jj)*sqrt(schmidt_base/schmidms)
# endif
# if defined key_trc_n2o

        ! Compute Schmidt number for N2O (Wanninkhof 2014)
        ! ------------------------------------------------

        schmin2o = polynomial(ttc, schmidt_coefficients_n2o)
        zkgn2o(ji, jj) = kgwanin(ji, jj)*sqrt(schmidt_base/schmin2o)
# endif
# if defined key_trc_ch4

        ! Compute Schmidt number for CH4 (Wanninkhof 2014)
        ! ------------------------------------------------

        schmich4 = polynomial(ttc, schmidt_coefficients_ch4)
        zkgch4(ji, jj) = kgwanin(ji, jj)*sqrt(schmidt_base/schmich4)
# endif
# if defined key_trc_cfc11

        ! Compute Schmidt number for CFC-11 (Wanninkhof 2014)
        ! ---------------------------------------------------

        schmicfc11 = polynomial(ttc, schmidt_coefficients_cfc11)
        zkgcfc11(ji, jj) = kgwanin(ji, jj)*sqrt(schmidt_base/schmicfc11)
# endif

        ! Correct atmospheric CO2 (pco2at in ppm) for 100% water vapor
        ! following Sarmiento et al., JGR 1992
        ! ------------------------------------------------------------

        ! Convert C to K
        ztkel = tsnche(ji, jj, 1, 1) + temzer
        ! Calculate saturation vapor pressure fraction

        zvapor = &
          exp(sarmiento_coeff(1) - sarmiento_coeff(2)*ztkel - sarmiento_coeff(3)/ztkel)

        ! Calculate partial pressure of CO2 in atm
        zpa = pco2at*(1.0_wp - zvapor)

        ! compute CO2 flux for the sea and air
        ! fld and flu are in mol/m2/s
        ! ------------------------------------

        fld(ji, jj) = zpa*chemc(ji, jj, 1)*1.0e3_wp*zkgco2(ji, jj)*tmask(ji, jj, 1)
        flu(ji, jj) = h2co3(ji, jj)*1.0e3_wp*zkgco2(ji, jj)*tmask(ji, jj, 1)
        dpco2(ji, jj) = min(h2co3(ji, jj)/chemc(ji, jj, 1) - zpa, 4000.0_wp)

        ! add tendency in mol/L/s
        ! -----------------------

        tr(ji, jj, 1, jpdic, Krhs) = tr(ji, jj, 1, jpdic, Krhs) &
                                     + (fld(ji, jj) - flu(ji, jj))/1000.0_wp/ &
                                     e3t_0(ji, jj, 1)

# if defined key_trc_piic

        cflx(ji, jj) = (278.0_wp*(1.0_wp - zvapor)*chemc(ji, jj, 1) - pih2co3(ji, jj)) &
                       *zkgco2(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jppiic, Krhs) = tr(ji, jj, 1, jppiic, Krhs) &
                                      + cflx(ji, jj)/e3t_0(ji, jj, 1)

        cflx(ji, jj) = cflx(ji, jj)*1.0e3_wp
# endif

        ! calculate cumulative flux mol/timestep

        qcumul(jpdic) = qcumul(jpdic) &
                        + (fld(ji, jj) - flu(ji, jj))*rfact*e1t(ji, jj)*e2t(ji, jj)

        ! Compute O2 flux
        ! ---------------

        oxy16 = tr(ji, jj, 1, jpoxy, Kbb)

        flu16(ji, jj) = (atcox*chemc(ji, jj, 3)*(1.0_wp - zvapor) - oxy16)*zkgo2(ji, jj) &
                        *tmask(ji, jj, 1)

        tr(ji, jj, 1, jpoxy, Krhs) = tr(ji, jj, 1, jpoxy, Krhs) &
                                     + flu16(ji, jj)/e3t_0(ji, jj, 1)

        qcumul(jpoxy) = qcumul(jpoxy) + flu16(ji, jj)*rfact*e1t(ji, jj)*e2t(ji, jj)
# if defined key_trc_dms

        ! Compute DMS flux
        ! ----------------

        fludms(ji, jj) = -tr(ji, jj, 1, jpdms, Kbb)*zkgdms(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpdms, Krhs) = tr(ji, jj, 1, jpdms, Krhs) &
                                     + fludms(ji, jj)/e3t_0(ji, jj, 1)

        ! calculate cumulative flux

        qcumul(jpdms) = qcumul(jpdms) &
                        + fludms(ji, jj)*1.0e3_wp*rfact*e1t(ji, jj)*e2t(ji, jj) &
                        *tmask(ji, jj, 1)

# endif
# if defined key_trc_n2o

        ! Compute N2O flux
        ! ----------------

        flun2s(ji, jj) = &
          (pn2oat*1e-9_wp*chemc(ji, jj, 4)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpn2s, Kbb))*zkgn2o(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpn2s, Krhs) = tr(ji, jj, 1, jpn2s, Krhs) &
                                     + flun2s(ji, jj)/e3t_0(ji, jj, 1)

        dpn2s(ji, jj) = tr(ji, jj, 1, jpn2s, Kbb)/chemc(ji, jj, 4) &
                        - pn2oat*1e-9_wp*(1.0_wp - zvapor)

# endif
# if defined key_trc_ch4

        fluch1(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch1, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch1, Krhs) = tr(ji, jj, 1, jpch1, Krhs) &
                                     + fluch1(ji, jj)/e3t_0(ji, jj, 1)

        fluch2(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch2, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch2, Krhs) = tr(ji, jj, 1, jpch2, Krhs) &
                                     + fluch2(ji, jj)/e3t_0(ji, jj, 1)

        fluch3(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch3, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch3, Krhs) = tr(ji, jj, 1, jpch3, Krhs) &
                                     + fluch3(ji, jj)/e3t_0(ji, jj, 1)

        fluch4(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch4, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch4, Krhs) = tr(ji, jj, 1, jpch4, Krhs) &
                                     + fluch4(ji, jj)/e3t_0(ji, jj, 1)

        fluch5(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch5, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch5, Krhs) = tr(ji, jj, 1, jpch5, Krhs) &
                                     + fluch5(ji, jj)/e3t_0(ji, jj, 1)

        dpch4(ji, jj) = tr(ji, jj, 1, jpch2, Kbb)/chemc(ji, jj, 5) &
                        - pch4at*1e-9_wp*(1.0_wp - zvapor)

        fluch6(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch6, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch6, Krhs) = tr(ji, jj, 1, jpch6, Krhs) &
                                     + fluch6(ji, jj)/e3t_0(ji, jj, 1)

        fluch7(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch7, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch7, Krhs) = tr(ji, jj, 1, jpch7, Krhs) &
                                     + fluch7(ji, jj)/e3t_0(ji, jj, 1)

        fluch8(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch8, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch8, Krhs) = tr(ji, jj, 1, jpch8, Krhs) &
                                     + fluch8(ji, jj)/e3t_0(ji, jj, 1)

        fluch9(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch9, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch9, Krhs) = tr(ji, jj, 1, jpch9, Krhs) &
                                     + fluch9(ji, jj)/e3t_0(ji, jj, 1)

        fluch10(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch10, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch10, Krhs) = tr(ji, jj, 1, jpch10, Krhs) &
                                      + fluch10(ji, jj)/e3t_0(ji, jj, 1)

        fluch11(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch11, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch11, Krhs) = tr(ji, jj, 1, jpch11, Krhs) &
                                      + fluch11(ji, jj)/e3t_0(ji, jj, 1)

        fluch12(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch12, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch12, Krhs) = tr(ji, jj, 1, jpch12, Krhs) &
                                      + fluch12(ji, jj)/e3t_0(ji, jj, 1)

        fluch13(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch13, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch13, Krhs) = tr(ji, jj, 1, jpch13, Krhs) &
                                      + fluch13(ji, jj)/e3t_0(ji, jj, 1)

        fluch14(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch14, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch14, Krhs) = tr(ji, jj, 1, jpch14, Krhs) &
                                      + fluch14(ji, jj)/e3t_0(ji, jj, 1)

        fluch15(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch15, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch15, Krhs) = tr(ji, jj, 1, jpch15, Krhs) &
                                      + fluch15(ji, jj)/e3t_0(ji, jj, 1)

        fluch16(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch16, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch16, Krhs) = tr(ji, jj, 1, jpch16, Krhs) &
                                      + fluch16(ji, jj)/e3t_0(ji, jj, 1)

        fluch17(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch17, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch17, Krhs) = tr(ji, jj, 1, jpch17, Krhs) &
                                      + fluch17(ji, jj)/e3t_0(ji, jj, 1)

        fluch18(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch18, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch18, Krhs) = tr(ji, jj, 1, jpch18, Krhs) &
                                      + fluch18(ji, jj)/e3t_0(ji, jj, 1)

        fluch19(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch19, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch19, Krhs) = tr(ji, jj, 1, jpch19, Krhs) &
                                      + fluch19(ji, jj)/e3t_0(ji, jj, 1)

        fluch20(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch20, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch20, Krhs) = tr(ji, jj, 1, jpch20, Krhs) &
                                      + fluch20(ji, jj)/e3t_0(ji, jj, 1)

        fluch21(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch21, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch21, Krhs) = tr(ji, jj, 1, jpch21, Krhs) &
                                      + fluch21(ji, jj)/e3t_0(ji, jj, 1)

        fluch22(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch22, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch22, Krhs) = tr(ji, jj, 1, jpch22, Krhs) &
                                      + fluch22(ji, jj)/e3t_0(ji, jj, 1)

        fluch23(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch23, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch23, Krhs) = tr(ji, jj, 1, jpch23, Krhs) &
                                      + fluch23(ji, jj)/e3t_0(ji, jj, 1)

        fluch24(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch24, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch24, Krhs) = tr(ji, jj, 1, jpch24, Krhs) &
                                      + fluch24(ji, jj)/e3t_0(ji, jj, 1)

        fluch25(ji, jj) = &
          (pch4at*1e-9_wp*chemc(ji, jj, 5)*(1.0_wp - zvapor) &
           - tr(ji, jj, 1, jpch25, Kbb))*zkgch4(ji, jj)*tmask(ji, jj, 1)

        tr(ji, jj, 1, jpch25, Krhs) = tr(ji, jj, 1, jpch25, Krhs) &
                                      + fluch25(ji, jj)/e3t_0(ji, jj, 1)

# endif
# if defined key_trc_cfc11
        hemisp = min(max((gphit(ji, jj) + 10.0_wp)/20.0_wp, 0.0_wp), 1.0_wp)

        pcfc11 = (sipcfc(yearrc, 1, 1)*hemisp + sipcfc(yearrc, 1, 2)*(1.0_wp - hemisp)) &
                 *1e-12_wp

        tr(ji, jj, 1, jpc11, Krhs) = tr(ji, jj, 1, jpc11, Krhs) &
                                     + (pcfc11*chemc(ji, jj, 6)*(1.0_wp - zvapor) &
                                        - tr(ji, jj, 1, jpc11, Kbb))*zkgcfc11(ji, jj) &
                                     *tmask(ji, jj, 1)/e3t_0(ji, jj, 1)

# endif
      end do
    end do
      !!
      !! ----------------
      !! Save diagnostics
      !! ----------------
      !!
# if defined key_trc_piic
    if (is_output("PICflx")) call output_variable("PICflx", cflx)
# endif

    do jj = ntsj, ntej
      do ji = ntsi, ntei
        cflx(ji, jj) = fld(ji, jj) - flu(ji, jj)
        pco2(ji, jj) = min(h2co3(ji, jj)/chemc(ji, jj, 1), 4000.0_wp)
      end do
    end do

    flu16(:, :) = flu16(:, :)*1000.0_wp
# if defined key_trc_dms
    fludms(:, :) = fludms(:, :)*1000.0_wp
# endif
# if defined key_trc_n2o
    flun2s(:, :) = flun2s(:, :)*1000.0_wp
# endif
# if defined key_trc_ch4
    fluch1(:, :) = fluch1(:, :)*1000.0_wp
    fluch2(:, :) = fluch2(:, :)*1000.0_wp
    fluch3(:, :) = fluch3(:, :)*1000.0_wp
    fluch4(:, :) = fluch4(:, :)*1000.0_wp
    fluch5(:, :) = fluch5(:, :)*1000.0_wp
    fluch6(:, :) = fluch6(:, :)*1000.0_wp
    fluch7(:, :) = fluch7(:, :)*1000.0_wp
    fluch8(:, :) = fluch8(:, :)*1000.0_wp
    fluch9(:, :) = fluch9(:, :)*1000.0_wp
    fluch10(:, :) = fluch10(:, :)*1000.0_wp
    fluch11(:, :) = fluch11(:, :)*1000.0_wp
    fluch12(:, :) = fluch12(:, :)*1000.0_wp
    fluch13(:, :) = fluch13(:, :)*1000.0_wp
    fluch14(:, :) = fluch14(:, :)*1000.0_wp
    fluch15(:, :) = fluch15(:, :)*1000.0_wp
    fluch16(:, :) = fluch16(:, :)*1000.0_wp
    fluch17(:, :) = fluch17(:, :)*1000.0_wp
    fluch18(:, :) = fluch18(:, :)*1000.0_wp
    fluch19(:, :) = fluch19(:, :)*1000.0_wp
    fluch20(:, :) = fluch20(:, :)*1000.0_wp
    fluch21(:, :) = fluch21(:, :)*1000.0_wp
    fluch22(:, :) = fluch22(:, :)*1000.0_wp
    fluch23(:, :) = fluch23(:, :)*1000.0_wp
    fluch24(:, :) = fluch24(:, :)*1000.0_wp
    fluch25(:, :) = fluch25(:, :)*1000.0_wp
# endif

    if (is_output("Cflx")) call output_variable("Cflx", cflx(:, :))
    if (is_output("dpCO2")) call output_variable("dpCO2", dpco2(:, :))
    if (is_output("pCO2")) call output_variable("pCO2", pco2(:, :))
    if (is_output("Oflx")) call output_variable("Oflx", flu16(:, :))
# if defined key_trc_dms
    if (is_output("DMSflux")) call output_variable("DMSflux", fludms(:, :))
# endif
# if defined key_trc_n2o
    if (is_output("N2Sflux")) call output_variable("N2Sflux", flun2s(:, :))
    if (is_output("dpN2S")) call output_variable("dpN2S", dpn2s)
# endif
# if defined key_trc_ch4
    if (is_output("CH1flux")) call output_variable("CH1flux", fluch1(:, :))
    if (is_output("CH2flux")) call output_variable("CH2flux", fluch2(:, :))
    if (is_output("CH3flux")) call output_variable("CH3flux", fluch3(:, :))
    if (is_output("CH4flux")) call output_variable("CH4flux", fluch4(:, :))
    if (is_output("CH5flux")) call output_variable("CH5flux", fluch5(:, :))
    if (is_output("dpCH2")) call output_variable("dpCH2", dpch4)
    if (is_output("CH6flux")) call output_variable("CH6flux", fluch6(:, :))
    if (is_output("CH7flux")) call output_variable("CH7flux", fluch7(:, :))
    if (is_output("CH8flux")) call output_variable("CH8flux", fluch8(:, :))
    if (is_output("CH9flux")) call output_variable("CH9flux", fluch9(:, :))
    if (is_output("CH10flux")) call output_variable("CH10flux", fluch10(:, :))
    if (is_output("CH11flux")) call output_variable("CH11flux", fluch11(:, :))
    if (is_output("CH12flux")) call output_variable("CH12flux", fluch12(:, :))
    if (is_output("CH13flux")) call output_variable("CH13flux", fluch13(:, :))
    if (is_output("CH14flux")) call output_variable("CH14flux", fluch14(:, :))
    if (is_output("CH15flux")) call output_variable("CH15flux", fluch15(:, :))
    if (is_output("CH16flux")) call output_variable("CH16flux", fluch16(:, :))
    if (is_output("CH17flux")) call output_variable("CH17flux", fluch17(:, :))
    if (is_output("CH18flux")) call output_variable("CH18flux", fluch18(:, :))
    if (is_output("CH19flux")) call output_variable("CH19flux", fluch19(:, :))
    if (is_output("CH20flux")) call output_variable("CH20flux", fluch20(:, :))
    if (is_output("CH21flux")) call output_variable("CH21flux", fluch21(:, :))
    if (is_output("CH22flux")) call output_variable("CH22flux", fluch22(:, :))
    if (is_output("CH23flux")) call output_variable("CH23flux", fluch23(:, :))
    if (is_output("CH24flux")) call output_variable("CH24flux", fluch24(:, :))
    if (is_output("CH25flux")) call output_variable("CH25flux", fluch25(:, :))
# endif

   !!======================================================================
  end subroutine calculate_fluxes
end module bgcflx
