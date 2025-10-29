SUBROUTINE bgcflx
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
   !!   'key_planktom'   :  use the PlankTOM ecosystem model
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
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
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
   !!----------------------------------------------------------------------
   !!
   !!    VARIABLE        TYPE          PURPOSE
   !!    --------        ------        --------
   !!
   !!    *NYEAR*         INTEGER       counts timesteps (years) of integration
   !!    alka            REAL          actual [ALK] [EQV/L]
   !!    akb             REAL          1. dissoc. constant of boric acid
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
#if defined key_planktom && key_top
!
! parameters and commons
   USE trc
   USE trp_trc
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables
   USE iom
!
   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: ji, jj
   INTEGER :: krorr, yearrc
   REAL    :: ttc, ttc2, ttc3, ttc4, ttcdms, ws
   REAL    :: za, zpa, zvapor, ztkel, oxy16
   REAL    :: ah2, alka, bot, ct1, zph
   REAL    :: schmico2, schmio2, schmidms
# if defined key_trc_piic
   REAL    :: piza, piph, piah2, piic
# endif
# if defined key_trc_n2o
   REAL    :: schmin2o
# endif
# if defined key_trc_ch4
   REAL    :: schmich4
# endif
# if defined key_trc_cfc11
   REAL    :: schmicfc11, pcfc11, hemisp
# endif
!
#  include "do_loop_substitute.h90"
#  include "domzgr_substitute.h90"
!
! Initialisation of variables
! ----------------------------
!
      dpco2  = 0.0
      pco2   = 0.0
      cflx   = 0.0
      flu16  = 0.0
# if defined key_trc_dms
      fludms = 0.0
# endif
      fld    = 0.0
      flu    = 0.0
!!
!! ------------------------------------------------------------
!! Calculate surface chemistry (pCO2 AND [H+] in surface layer)
!! ------------------------------------------------------------
!!
      yearrc = ndastp/10000-int(yrcfc(1))+1  !  1 record per year in atmco2cfc.dat
      DO_2D( 0, 0, 0, 0 )
!
! total borate
        bot  = borat(ji,jj,1)
        ct1  = trn(ji,jj,1,jpdic)
        alka = trn(ji,jj,1,jptal)
        zph  = amax1(hi(ji,jj,1),1.E-10)
# if defined key_trc_piic
        piic = trn(ji,jj,1,jppiic)
        piph = amax1(pihi(ji,jj,1),1.E-10)
# endif
!
! calculate [alk]([CO3--], [HCO3-])
        DO krorr = 1, 15
          za = alka-(akw3(ji,jj,1)/zph-zph+bot/(1.+zph/akb3(ji,jj,1)))
!
! calculate [H+] AND [H2CO3]
          ah2 = sqrt((ct1-za)**2+4*(za*ak23(ji,jj,1)/ak13(ji,jj,1))*(2*ct1-za))
          zph = 0.5*ak13(ji,jj,1)/za*((ct1-za)+ah2)
# if defined key_trc_piic
          piza  = alka-(akw3(ji,jj,1)/piph-piph+bot/(1.+piph/akb3(ji,jj,1)))
          piah2 = sqrt((piic-piza)**2+4*(piza*ak23(ji,jj,1)/ak13(ji,jj,1))*(2*piic-piza))
          piph  = 0.5*ak13(ji,jj,1)/piza*((piic-piza)+piah2)
# endif
        END DO
        hi(ji,jj,1)  = zph
        h2co3(ji,jj) = (2*ct1-za)/(2.+ak13(ji,jj,1)/zph)
!
# if defined key_trc_piic
        pihi(ji,jj,1)  = piph
        pih2co3(ji,jj) = (2*piic-piza)/(2.+ak13(ji,jj,1)/piph)
# endif
      END_2D
!!
!! --------------
!! Compute fluxes
!! --------------
!!
! Compute gas exchange coefficients
! ---------------------------------
!
      DO_2D( 0, 0, 0, 0 )
        ttc    = min(39.,tsnche(ji,jj,1,1))
        ttc2   = ttc**2
        ttc3   = ttc**3
        ttc4   = ttc**4
# if defined key_trc_dms
        ttcdms = min(36.,tsnche(ji,jj,1,1))
# endif
!
! use wind speed in m/s
        ws = wndm(ji,jj)
!
! this is Wanninkhof (2014) equation 12, in cm/h
        kgwanin(ji,jj) = 0.251*ws*ws
!
! convert from cm/h to m/s and apply ice cover
        kgwanin(ji,jj) = kgwanin(ji,jj)/100./3600.*(1-fr_i(ji,jj))
!
! Compute Schmidt number for CO2 (Wanninkhof 2014)
! ------------------------------------------------
!
        schmico2 = 2116.8-136.25*ttc+4.7353*ttc2-0.092307*ttc3+0.0007555*ttc4
        zkgco2(ji,jj) = kgwanin(ji,jj)*sqrt(660./schmico2)
!
! Compute Schmidt number for O2 (Wanninkhof 2014)
! -----------------------------------------------
!
        schmio2 = 1920.4-135.6*ttc+5.2122*ttc2-0.10939*ttc3+0.00093777*ttc4
        zkgo2(ji,jj) = kgwanin(ji,jj)*sqrt(660./schmio2)
!
# if defined key_trc_dms
!
! Compute Schmidt number for DMS (Wanninkhof 2014)
! ------------------------------------------------
!
        schmidms = 2855.7-177.63*ttcdms+6.0438*ttcdms**2-0.11645*ttcdms**3+0.00094743*ttcdms**4
        zkgdms(ji,jj) = kgwanin(ji,jj)*sqrt(660./schmidms)
# endif
# if defined key_trc_n2o
!
! Compute Schmidt number for N2O (Wanninkhof 2014)
! ------------------------------------------------
!
        schmin2o = 2356.2-166.38*ttc+6.3952*ttc2-0.13422*ttc3+0.0011506*ttc4
        zkgn2o(ji,jj) = kgwanin(ji,jj)*sqrt(660./schmin2o)
# endif
# if defined key_trc_ch4
!
! Compute Schmidt number for CH4 (Wanninkhof 2014)
! ------------------------------------------------
!
        schmich4 = 2101.2-131.54*ttc+4.4931*ttc**2-0.08676*ttc**3+0.00070663*ttc**4
        zkgch4(ji,jj) = kgwanin(ji,jj)*sqrt(660./schmich4)
# endif
# if defined key_trc_cfc11
!
! Compute Schmidt number for CFC-11 (Wanninkhof 2014)
! ---------------------------------------------------
!
        schmicfc11 = 3579.2-222.63*ttc+7.5749*ttc2-0.14595*ttc3+0.0011874*ttc4
        zkgcfc11(ji,jj) = kgwanin(ji,jj)*sqrt(660./schmicfc11)
# endif
!
! Correct atmospheric CO2 (pco2at in ppm) for 100% water vapor
! following Sarmiento et al., JGR 1992
! ------------------------------------------------------------
!
        ztkel  = tsnche(ji,jj,1,1)+temzer
        zvapor = exp( 20.1050 - 0.0097982 * ztkel - 6163.10/ztkel)
        zpa    = pco2at * (1. - zvapor)
!
! compute CO2 flux for the sea and air
! fld and flu are in mol/m2/s
! ------------------------------------
!
        fld(ji,jj)   = zpa*chemc(ji,jj,1)*1.e3*zkgco2(ji,jj)*tmask(ji,jj,1)
        flu(ji,jj)   = h2co3(ji,jj)      *1.e3*zkgco2(ji,jj)*tmask(ji,jj,1)
        dpco2(ji,jj) = min(h2co3(ji,jj)/chemc(ji,jj,1)-zpa,4000.)
!
! add tendency in mol/L/s
! -----------------------
!
        trn(ji,jj,1,jpdic) = trn(ji,jj,1,jpdic)+(fld(ji,jj)-flu(ji,jj))/1000./e3t_0(ji,jj,1)*rfact
# if defined key_trc_piic
        cflx(ji,jj) = (278.*(1.-zvapor)*chemc(ji,jj,1)               &
      &   -pih2co3(ji,jj))*zkgco2(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jppiic) = trn(ji,jj,1,jppiic)+cflx(ji,jj)/e3t_0(ji,jj,1)*rfact
        cflx(ji,jj) = cflx(ji,jj)*1.e3
# endif
!
! calculate cumulative flux mol/timestep
        qcumul(jpdic)=qcumul(jpdic)+(fld(ji,jj)-flu(ji,jj))*rfact*e1t(ji,jj)*e2t(ji,jj)
!
! Compute O2 flux
! ---------------
!
        oxy16 = trn(ji,jj,1,jpoxy)
        flu16(ji,jj) = (atcox*chemc(ji,jj,3)*(1.-zvapor) - oxy16)*zkgo2(ji,jj) * tmask(ji,jj,1)
        trn(ji,jj,1,jpoxy) = trn(ji,jj,1,jpoxy)+flu16(ji,jj)/e3t_0(ji,jj,1)*rfact
        qcumul(jpoxy) = qcumul(jpoxy)+flu16(ji,jj)*rfact*e1t(ji,jj)*e2t(ji,jj)
# if defined key_trc_dms
!
! Compute DMS flux
! ----------------
!
        fludms(ji,jj) = -trn(ji,jj,1,jpdms)*zkgdms(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpdms) = trn(ji,jj,1,jpdms)+fludms(ji,jj)/e3t_0(ji,jj,1)*rfact
!
! calculate cumulative flux
        qcumul(jpdms) = qcumul(jpdms)+fludms(ji,jj)*1.e3*rfact*e1t(ji,jj)     &
      &   *e2t(ji,jj)*tmask(ji,jj,1)
# endif
# if defined key_trc_n2o
!
! Compute N2O flux
! ----------------
!
        flun2s(ji,jj) = (pn2oat*1e-9*chemc(ji,jj,4)*(1.-zvapor)-              &
      &   trn(ji,jj,1,jpn2s))*zkgn2o(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpn2s) = trn(ji,jj,1,jpn2s)+flun2s(ji,jj)/e3t_0(ji,jj,1)*rfact
        dpn2s(ji,jj) = trn(ji,jj,1,jpn2s)/chemc(ji,jj,4)-pn2oat*1e-9*(1.-zvapor)
# endif
# if defined key_trc_ch4
        fluch1(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch1))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch1) = trn(ji,jj,1,jpch1)+fluch1(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch2(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch2))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch2) = trn(ji,jj,1,jpch2)+fluch2(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch3(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch3))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch3) = trn(ji,jj,1,jpch3)+fluch3(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch4(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch4))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch4) = trn(ji,jj,1,jpch4)+fluch4(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch5(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch5))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch5) = trn(ji,jj,1,jpch5)+fluch5(ji,jj)/e3t_0(ji,jj,1)*rfact
        dpch4(ji,jj)=trn(ji,jj,1,jpch2)/chemc(ji,jj,5)-pch4at*1e-9*(1.-zvapor)
        fluch6(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch6))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch6) = trn(ji,jj,1,jpch6)+fluch6(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch7(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch7))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch7) = trn(ji,jj,1,jpch7)+fluch7(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch8(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch8))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch8) = trn(ji,jj,1,jpch8)+fluch8(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch9(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                              &
      &   trn(ji,jj,1,jpch9))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch9) = trn(ji,jj,1,jpch9)+fluch9(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch10(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch10))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch10) = trn(ji,jj,1,jpch10)+fluch10(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch11(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch11))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch11) = trn(ji,jj,1,jpch11)+fluch11(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch12(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch12))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch12) = trn(ji,jj,1,jpch12)+fluch12(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch13(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch13))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch13) = trn(ji,jj,1,jpch13)+fluch13(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch14(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch14))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch14) = trn(ji,jj,1,jpch14)+fluch14(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch15(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch15))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch15) = trn(ji,jj,1,jpch15)+fluch15(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch16(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch16))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch16) = trn(ji,jj,1,jpch16)+fluch16(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch17(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch17))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch17) = trn(ji,jj,1,jpch17)+fluch17(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch18(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch18))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch18) = trn(ji,jj,1,jpch18)+fluch18(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch19(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch19))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch19) = trn(ji,jj,1,jpch19)+fluch19(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch20(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch20))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch20) = trn(ji,jj,1,jpch20)+fluch20(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch21(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch21))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch21) = trn(ji,jj,1,jpch21)+fluch21(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch22(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch22))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch22) = trn(ji,jj,1,jpch22)+fluch22(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch23(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch23))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch23) = trn(ji,jj,1,jpch23)+fluch23(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch24(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch24))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch24) = trn(ji,jj,1,jpch24)+fluch24(ji,jj)/e3t_0(ji,jj,1)*rfact
        fluch25(ji,jj) = (pch4at*1e-9*chemc(ji,jj,5)*(1.-zvapor)-                             &
      &   trn(ji,jj,1,jpch25))*zkgch4(ji,jj)*tmask(ji,jj,1)
        trn(ji,jj,1,jpch25) = trn(ji,jj,1,jpch25)+fluch25(ji,jj)/e3t_0(ji,jj,1)*rfact
# endif
# if defined key_trc_cfc11
        hemisp = min(max((gphit(ji,jj)+10.)/20.,0.),1.)
        pcfc11 = (sipcfc(yearrc,1,1)*hemisp+sipcfc(yearrc,1,2)*(1.-hemisp))*1e-12
        trn(ji,jj,1,jpc11) = trn(ji,jj,1,jpc11)+(pcfc11*chemc(ji,jj,6)                &
      &   *(1.-zvapor)-trn(ji,jj,1,jpc11))*zkgcfc11(ji,jj)                            &
      &   *tmask(ji,jj,1)/e3t_0(ji,jj,1)*rfact
# endif
      END_2D
!!
!! ----------------
!! Save diagnostics
!! ----------------
!!
# if defined key_trc_piic
      IF( iom_use('PICflx') ) CALL iom_put("PICflx", cflx )
# endif
!
      DO_2D( 0, 0, 0, 0 )
        cflx(ji,jj) = fld(ji,jj) - flu(ji,jj)
        pco2(ji,jj) = min(h2co3(ji,jj)/chemc(ji,jj,1),4000.)
      END_2D
!
      flu16(2:jpi-1,2:jpj-1)   = flu16(2:jpi-1,2:jpj-1)*1000.
# if defined key_trc_dms
      fludms(2:jpi-1,2:jpj-1)  = fludms(2:jpi-1,2:jpj-1)*1000.
# endif
# if defined key_trc_n2o
      flun2s(2:jpi-1,2:jpj-1)  = flun2s(2:jpi-1,2:jpj-1)*1000.
# endif
# if defined key_trc_ch4
      fluch1(2:jpi-1,2:jpj-1)  = fluch1(2:jpi-1,2:jpj-1)*1000.
      fluch2(2:jpi-1,2:jpj-1)  = fluch2(2:jpi-1,2:jpj-1)*1000.
      fluch3(2:jpi-1,2:jpj-1)  = fluch3(2:jpi-1,2:jpj-1)*1000.
      fluch4(2:jpi-1,2:jpj-1)  = fluch4(2:jpi-1,2:jpj-1)*1000.
      fluch5(2:jpi-1,2:jpj-1)  = fluch5(2:jpi-1,2:jpj-1)*1000.
      fluch6(2:jpi-1,2:jpj-1)  = fluch6(2:jpi-1,2:jpj-1)*1000.
      fluch7(2:jpi-1,2:jpj-1)  = fluch7(2:jpi-1,2:jpj-1)*1000.
      fluch8(2:jpi-1,2:jpj-1)  = fluch8(2:jpi-1,2:jpj-1)*1000.
      fluch9(2:jpi-1,2:jpj-1)  = fluch9(2:jpi-1,2:jpj-1)*1000.
      fluch10(2:jpi-1,2:jpj-1) = fluch10(2:jpi-1,2:jpj-1)*1000.
      fluch11(2:jpi-1,2:jpj-1) = fluch11(2:jpi-1,2:jpj-1)*1000.
      fluch12(2:jpi-1,2:jpj-1) = fluch12(2:jpi-1,2:jpj-1)*1000.
      fluch13(2:jpi-1,2:jpj-1) = fluch13(2:jpi-1,2:jpj-1)*1000.
      fluch14(2:jpi-1,2:jpj-1) = fluch14(2:jpi-1,2:jpj-1)*1000.
      fluch15(2:jpi-1,2:jpj-1) = fluch15(2:jpi-1,2:jpj-1)*1000.
      fluch16(2:jpi-1,2:jpj-1) = fluch16(2:jpi-1,2:jpj-1)*1000.
      fluch17(2:jpi-1,2:jpj-1) = fluch17(2:jpi-1,2:jpj-1)*1000.
      fluch18(2:jpi-1,2:jpj-1) = fluch18(2:jpi-1,2:jpj-1)*1000.
      fluch19(2:jpi-1,2:jpj-1) = fluch19(2:jpi-1,2:jpj-1)*1000.
      fluch20(2:jpi-1,2:jpj-1) = fluch20(2:jpi-1,2:jpj-1)*1000.
      fluch21(2:jpi-1,2:jpj-1) = fluch21(2:jpi-1,2:jpj-1)*1000.
      fluch22(2:jpi-1,2:jpj-1) = fluch22(2:jpi-1,2:jpj-1)*1000.
      fluch23(2:jpi-1,2:jpj-1) = fluch23(2:jpi-1,2:jpj-1)*1000.
      fluch24(2:jpi-1,2:jpj-1) = fluch24(2:jpi-1,2:jpj-1)*1000.
      fluch25(2:jpi-1,2:jpj-1) = fluch25(2:jpi-1,2:jpj-1)*1000.
# endif
!
      WHERE (tmask(:,:,1) == 0 )
        cflx = ncf_fill
        dpco2 = ncf_fill
        flu16 = ncf_fill
# if defined key_trc_dms
        fludms = ncf_fill
# endif
# if defined key_trc_n2o
        flun2s = ncf_fill
# endif
# if defined key_trc_ch4
        fluch4 = ncf_fill
# endif
      END WHERE
!
      IF( iom_use('Cflx') )  CALL iom_put("Cflx",  cflx(:,:) )
      IF( iom_use('dpCO2') ) CALL iom_put("dpCO2", dpco2(:,:) )
      IF( iom_use('pCO2') )  CALL iom_put("pCO2",  pco2(:,:) )
      IF( iom_use('Oflx') )  CALL iom_put("Oflx",  flu16(:,:) )
# if defined key_trc_dms
      IF( iom_use('DMSflux') ) CALL iom_put("DMSflux", fludms(:,:) )
# endif
# if defined key_trc_n2o
      IF( iom_use('N2Sflux') ) CALL iom_put("N2Sflux", flun2s(:,:) )
      IF( iom_use('dpN2S') )   CALL iom_put("dpN2S", dpn2s)
# endif
# if defined key_trc_ch4
      IF( iom_use('CH1flux') )  CALL iom_put("CH1flux", fluch1(:,:) )
      IF( iom_use('CH2flux') )  CALL iom_put("CH2flux", fluch2(:,:) )
      IF( iom_use('CH3flux') )  CALL iom_put("CH3flux", fluch3(:,:) )
      IF( iom_use('CH4flux') )  CALL iom_put("CH4flux", fluch4(:,:) )
      IF( iom_use('CH5flux') )  CALL iom_put("CH5flux", fluch5(:,:) )
      IF( iom_use('dpCH2') )    CALL iom_put("dpCH2",   dpch4       )
      IF( iom_use('CH6flux') )  CALL iom_put("CH6flux", fluch6(:,:) )
      IF( iom_use('CH7flux') )  CALL iom_put("CH7flux", fluch7(:,:) )
      IF( iom_use('CH8flux') )  CALL iom_put("CH8flux", fluch8(:,:) )
      IF( iom_use('CH9flux') )  CALL iom_put("CH9flux", fluch9(:,:) )
      IF( iom_use('CH10flux') ) CALL iom_put("CH10flux",fluch10(:,:) )
      IF( iom_use('CH11flux') ) CALL iom_put("CH11flux",fluch11(:,:) )
      IF( iom_use('CH12flux') ) CALL iom_put("CH12flux",fluch12(:,:) )
      IF( iom_use('CH13flux') ) CALL iom_put("CH13flux",fluch13(:,:) )
      IF( iom_use('CH14flux') ) CALL iom_put("CH14flux",fluch14(:,:) )
      IF( iom_use('CH15flux') ) CALL iom_put("CH15flux",fluch15(:,:) )
      IF( iom_use('CH16flux') ) CALL iom_put("CH16flux",fluch16(:,:) )
      IF( iom_use('CH17flux') ) CALL iom_put("CH17flux",fluch17(:,:) )
      IF( iom_use('CH18flux') ) CALL iom_put("CH18flux",fluch18(:,:) )
      IF( iom_use('CH19flux') ) CALL iom_put("CH19flux",fluch19(:,:) )
      IF( iom_use('CH20flux') ) CALL iom_put("CH20flux",fluch20(:,:) )
      IF( iom_use('CH21flux') ) CALL iom_put("CH21flux",fluch21(:,:) )
      IF( iom_use('CH22flux') ) CALL iom_put("CH22flux",fluch22(:,:) )
      IF( iom_use('CH23flux') ) CALL iom_put("CH23flux",fluch23(:,:) )
      IF( iom_use('CH24flux') ) CALL iom_put("CH24flux",fluch24(:,:) )
      IF( iom_use('CH25flux') ) CALL iom_put("CH25flux",fluch25(:,:) )
# endif
#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcflx
