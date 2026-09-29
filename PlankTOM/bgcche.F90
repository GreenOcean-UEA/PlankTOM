module bgcche
  implicit none(type, external)

  private
  public :: compute_chemical_variables
contains
  subroutine compute_chemical_variables

    ! begin-doc
   !!======================================================================
   !!                    ***  ROUTINE bgcche  ***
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
   !!   Purpose     :  sets chemical constants
   !!
   !!   Method      :  1) set constants for carbonate chemistry as described in Broecker et al.
   !!                     (1982, Geosecs) and Edmond A. Gieskes (1970)
   !!
   !!                  2) initiate [CO3--] and ph-value by iteration (Newton-Raphson method for
   !!                     solving nonlinear simultaneous equations, see e.g. Scarborough, J. (1958))
   !!
   !!   External    :  *RHO* - half precision function, equation state of seawater
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Berner, R. A. (1976) The Solubility of Calcite and Aragonite in Sea
   !!                  Water at Atmospheric Pressure and 34.5 o/oo Salinity. American Journal
   !!                  of Science, vol. 276, 713-730. (k'sp(aragonite)=1.45 k'sp(calcite))
   !!
   !!                  Broecker, W.S., D.W. Spencer, and H. Craig (1982) Geosecs Pacific
   !!                  Expedition. vol. 3.. Hydrographic Data 1973-1974, Superintendant of
   !!                  Documents, U.S. Government Printing Office, Washington, D.C., 137 pp..
   !!
   !!                  Culberson, C.H., and R.M. Pytkowicz (1968) Effect on Pressure on
   !!                  Carbonic Acid, Boric Acid and the ph in Sea Water. Limnology and
   !!                  Oceanography, vol. 13, 403-417.
   !!
   !!                  Dickson, A.G., and J.P. Riley (1979) The Estimation of Acid
   !!                  Dissociation Constants in Seawater. Media from Potentiometric
   !!                  Titrations With Strong Base. I. The Ionic Product of Water - KW.
   !!                  Marine Chemistry, vol. 7, 89-99.
   !!
   !!                  Edmond, J.M., and J.M.T.M. Gieskes (1970) On the Calculation of the
   !!                  Degree of Saturation of Sea Water With Respect to Calcium Carbonate
   !!                  Under in Situ Conditions. Geochim. et Cosmochim. Acta, 34, 1261-1291.
   !!
   !!                  Ingle, S.E. (1800) Solubility of Calcite in the Ocean.
   !!                  Marine Chemistry, vol. 3, 301-319.
   !!
   !!                  Ingle, S.E., C.H. Culberson, J.E. Hawley, and R.M. Pytkowicz (1973)
   !!                  The Solubility of Calcite in Seawater at Atmospheric Pressure and
   !!                  35 o/oo Salinity. Marine Chemistry, vol. 1, 295-307.
   !!
   !!                  Riley, J. P., and G. Skirrow, Eds. (1965) Chemical Oceanography.
   !!                  vol. 1, 712 pp., Academic Press, London A. New York.
   !!
   !!                  Scarborough, J. (1958) Numerical Mathematical Analysis.
   !!                  Oxford University Press, London, 4th Ed., 576 pp..
   !!
   !!                  Weiss, R. F. (1970) The Solubility of Nitrogen Oxygen and Argon in
   !!                  Water and Seawater. Deep-Sea Research, vol. 17, 721-735.
   !!
   !!                  Weiss, R. F. (1974) Carbon Dioxide in Water and Seawater: The
   !!                  Solubility of a Non Ideal Gas. Marine Chemistry, vol. 2, 203-215.
   !!
   !!                  Wooster, W.S., A.J. Lee, and G. Dietrich (1969) Redefinition Of
   !!                  Salinity. Z. Geophys., vol. 35, 611-613.
   !!
   !!----------------------------------------------------------------------
   !!
   !!    VARIABLE      TYPE          PURPOSE
   !!    --------      ----          -------
   !!
   !!    pres          REAL          approximate pressure at depth of u-points in bar, dummy var
   !!    tc            REAL          temperature at ocean grid points (deg c), dummy variable
   !!    cl            REAL          chlorinity (cl(o/oo)=s(o/oo)/1.80655)
   !!                                  after Wooster et al., 1969 (c.f. Kalle/Dietrich , p. 60)
   !!    akw           REAL          kw, h2o dissoc. constant, lit ?
   !!    h             REAL          [h+], dummy variable
   !!    rrr           REAL          [co3--] [mole/l], dummy variable
   !!    c             REAL          given [sum(12c)o2] [mole/l], dummy variable
   !!    a             REAL          alkalinity [eqv/l] as function of [co3--] and [h+], dummy var
   !!
   !!---------------------------------------------------------------------
    ! end-doc

    ! parameters and commons
    ! sms trends
    use sms_planktom, only: tsnche, chemc, akw3, akb3, ak13, ak23, aksp, aksara, borat,  &
       &   qtt, cek0, oxy, rrr, bor, ak0, ak1, ak2, ckb, ck1, ck2, ckw, aksp0, cpexp,    &
       &   temzer, perc, salchl, smicr, oxyco, thousi, bor1, bor2, third, rgas, aracal,  &
       &   c00, c01, c02, c03, c04, c05, c10, c11, c12, c13, c14, c15, c16, c17,         &
       &   c20, c21, c22, c23, c24, c25, c26, c27,                                       &
       &   cb0, cb1, cb2, cb3, cb4, cb5, cb6, cb7, cb8, cb9, cb10, cb11,                 &
       &   cw0, cw1, cw2, cw3, cw4, cw5, cw6, ox0, ox1, ox2, ox3, ox4, ox5,              &
       &   akcc1, akcc2, akcc3, akcc4,                                                   &
       &   devkb, devkbt, devk1, devk1t, devk2, devk2t, devks, devkst
    ! Ocean variables
    use oce_trc, only: wp, lwp, numout, jpk, ntsi, ntsj, ntei, ntej,   &
        &   tmask, gdept_1d, rhop

! local variables
    integer :: ji, jj, jk
    real(wp) :: tkel, qtt2, sal, sal15
    real(wp) :: zlogt, zqtt, zsqrt, ztr
    real(wp) :: akb, cl, pres, tc
!
# if defined key_trc_n2o
    real(wp) :: n2osol
# endif
# if defined key_trc_ch4
    real(wp) :: ch4sol
# endif
    real(wp) :: cfc11sol
!
    if (lwp) call flush (numout)
!!
!!---------------------------------------------------------------------
!! Chemical constants - surface layer
!!---------------------------------------------------------------------
!!
! vertical slab
! -------------
!
    do jj = ntsj, ntej
      do ji = ntsi, ntei
!
! set absolute temperature
        tkel = tsnche(ji, jj, 1, 1) + temzer
        qtt = tkel*perc
        qtt2 = qtt**2
        sal = tsnche(ji, jj, 1, 2) + (1 - tmask(ji, jj, 1))*35
        zqtt = log(qtt)
!
! chlorinity (Wooster et al., 1969)
        cl = sal*salchl
!
! ln(k0) of solubility of co2 (eq. 12, Weiss, 1974)
        cek0 = c00 + c01/qtt + c02*zqtt + sal*(c03 + c04*qtt + c05*qtt2)
        ak0 = exp(cek0)*smicr
        chemc(ji, jj, 1) = ak0
!
! ln(k0) of solubility of o2 and n2 (eq. 4, Weiss, 1970)
        oxy = ox0 + ox1/qtt + ox2*zqtt + sal*(ox3 + ox4*qtt + ox5*qtt2)
        chemc(ji, jj, 3) = exp(oxy)*oxyco
# if defined key_trc_n2o
!
! solubility of N2O (Weiss & Price 1980)
        n2osol = -62.7062_wp + 97.3066_wp/qtt + 24.1406_wp*zqtt + sal*(-0.058420_wp     &
      &   + 0.0331983_wp*qtt - 0.0051313_wp*qtt2)
        chemc(ji, jj, 4) = exp(n2osol)
# endif
# if defined key_trc_ch4
!
! solubility of CH4 (Wanninkhof et al. 2014)
        ch4sol = -415.2807_wp + 596.8104_wp/qtt + 379.2599_wp*zqtt - 62.0757_wp*qtt     &
      &   + sal*(-0.059160_wp + 0.032174_wp*qtt - 0.0048198_wp*qtt2)
        chemc(ji, jj, 5) = exp(ch4sol)*1e-9_wp
# endif
        cfc11sol = -134.1536_wp + 203.2156_wp/qtt + 56.232_wp*zqtt + &
      &   sal*(-0.144449_wp + 0.092952_wp*qtt - 0.0159977_wp*qtt2)
        chemc(ji, jj, 6) = exp(cfc11sol)
!
! density of seawater and total borate in mole/
        rrr = rhop(ji, jj, 1)*thousi
        bor = bor1*rrr*cl*bor2
        chemc(ji, jj, 2) = bor
      end do
    end do
!
! chemical constants - deep ocean
    do jk = 1, jpk
      do jj = ntsj, ntej
        do ji = ntsi, ntei
!
! approx. seawater pressure at u-point depth (bar)
          pres = 1.025e-1_wp*gdept_1d(jk)
!
! set limits for seawater temp. and salinity (this is done to avoid computational crash at dry
! points during calculation of chemical constants)
!
! set absolute temperature
          tkel = tsnche(ji, jj, jk, 1) + temzer
          qtt = tkel*perc
          sal = tsnche(ji, jj, jk, 2) + (1 - tmask(ji, jj, jk))*35
          zsqrt = sqrt(sal)
          sal15 = sal**1.5_wp
          zlogt = log(tkel)
          ztr = 1/tkel
!
! chlorinity (Wooster et al., 1969)
          cl = sal*salchl
!
! ln(k0) of solubility of co2 (eq. 12, Weiss, 1974)
          cek0 = c00 + c01/qtt + c02*log(qtt) +  &
        &   sal*(c03 + c04*qtt + c05*qtt**2)
!
! coefficient ocmip
          ckb = (cb0 + cb1*zsqrt + cb2*sal + cb3*sal15 + cb4*sal**2)*ztr   &
        &   + (cb5 + cb6*zsqrt + cb7*sal) +                              &
        &  (cb8 + cb9*zsqrt + cb10*sal)*zlogt + cb11*zsqrt*tkel
          ck1 = c10*ztr + c11 + c12*zlogt + (c13*ztr + c14)*zsqrt +         &
        &   c15*sal + c16*sal15 + log(1 + c17*sal)
          ck2 = c20*ztr + c21 + c22*zlogt + (c23*ztr + c24)*zsqrt + c25*sal  &
        &   + c26*sal15 + log(1 + c27*sal)
!
! pkw (h2o) (Dickson and Riley, 1979)
          ckw = cw0*ztr + cw1 + cw2*zlogt + (cw3*ztr + cw4 + cw5*zlogt)*     &
        &   zsqrt + cw6*sal
!
! ln(k0) of solubility of o2 (eq. 4, Weiss, 1970)
          oxy = ox0 + ox1/qtt + ox2*log(qtt) + sal*(ox3 + ox4*qtt + ox5*qtt**2)
!
! k1, k2 of carbonic acid, kb of boric acid, kw (h2o) (lit.?)
          ak1 = exp(ck1)
          ak2 = exp(ck2)
          akb = exp(ckb)
          akw3(ji, jj, jk) = exp(ckw)
!
! apparent solubility product k'sp of calcite in seawater (S=27-43, T=2-25 DEG C) at pres=0
! (atmosph. pressure) (Ingle, 1800, eq. 6)
          aksp0 = 1.e-7_wp*(akcc1 + akcc2*sal**(third) + akcc3*log10(sal) &
        &   + akcc4*tkel**2)
!
! formula for cpexp after Edmond and Gieskes (1970)
!   - reference to Culberson and Pytkoqicz (1968) as made in Broecker et al. (1982) is incorrect;
!     here rgas is taken tenfold to correct for the notation of pres in dbar instead of bar and the
!     expression for cpexp is multiplied by ln(10.) to allow use of exp-function with basis e in
!     the formula for akspp (cf. Edmond and Gieskes (1970), p. 1285 and p. 1286 (the small formula
!     on p. 1286 is right and consistent with the sign in partial molar volume change as shown on
!     p. 1285))
          cpexp = pres/(rgas*tkel)
!
! kb of boric acid, k1,k2 of carbonic acid pressure correction after culberson and pytkowicz (1968)
! (cf. broecker et al., 1982)
          tc = tsnche(ji, jj, jk, 1) + (1 - tmask(ji, jj, jk))*20
          akb3(ji, jj, jk) = akb*exp(cpexp*(devkb - devkbt*tc))
          ak13(ji, jj, jk) = ak1*exp(cpexp*(devk1 - devk1t*tc))
          ak23(ji, jj, jk) = ak2*exp(cpexp*(devk2 - devk2t*tc))
!
! apparent solubility product k'sp of calcite (or aragonite) as function of pressure following
! Edmond and Gieskes (1970) (p. 1285) and Berner (1976)
          aksp(ji, jj, jk) = aracal*aksp0*exp(cpexp*(devks - devkst*tc))
!
! solubility Aragonite, based on arafra=1. see trcini.dgom.F90
          aksara(ji, jj, jk) = 1.45_wp*aksp0*exp(cpexp*(32.8_wp - devkst*tc))
!
! density of seawater and total borate concentr. [moles/l]
          rrr = rhop(ji, jj, jk)*thousi
          bor = bor1*rrr*cl*bor2
          borat(ji, jj, jk) = bor
        end do
      end do
    end do
!
    if (lwp) call flush (numout)

   !!======================================================================
  end subroutine compute_chemical_variables
end module bgcche
