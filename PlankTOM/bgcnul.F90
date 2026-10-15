module bgcnul
  implicit none(type, external)

  private

  public prevent_negativity

contains
  subroutine prevent_negativity(Kbb)

    ! begin-doc
   !!======================================================================
   !!                       ***  ROUTINE bgcnul  ***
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
   !!   'key_trc_dms'    :  includes the DMS cycle and fluxes
   !!   'key_trc_foram'  :  includes zooplankton calcifiers (foram)
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Purpose     :  sets some processes to zero to protect passive tracers from going negative
   !!                    - variables using xcond are based on 0 or 1 multiplying factor
   !!                    - variables using zprotec are based on a gradual multiplying factor
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!----------------------------------------------------------------------
    ! end-doc
! parameters and commons
    use trp_trc, only: tr, rtrn    !  passive tracers
    use sms_planktom, only: bactge, remdoc, rempoc, remhoc, remgoc, remgon,       &  !  sms trends
       &   remdsi, remsfe, rembfe, remufe, resbac, resphy, reszoo,                &
       &   grarem, grazoo, grazoc, grazof, grapoc, grafer, grizoo, jpfoo,         &
       &   mgezoo, prophy, docphy, prorca3, losbsi, delo2, denitr,                &
       &   deppo4, depnit, depsil, depdoc, deppoc, depfer, atmdin, irondep,       &
       &   sidep, rbafer, ubafer, xscave, xagg, xaggfe, xaggdoc, xaggdoc2,        &
       &   snkpoc, snkgoc, snkhoc, snkgon, snksfe, snkbfe, snkufe, snkdsi,        &
       &   snkcal, snkara, torcru, ferat3, ratc2n, ratn2c, rato2c, ngochoc,       &
       &   nn_sizzoo, nn_gonmin, nn_gonmax, rn_sigzoo, rn_denno3, rn_unazoo,      &
       &   dinpft, stofoo
# if ! defined key_trc_foram
    use sms_planktom, only: torgel
# endif
# if defined key_trc_dms
    use sms_planktom, only: prodmd, prodms, degdmd, degdms, dmddms,   &
       &   dmd_snkcount, dms_snkcount
# endif
    use oce_trc, only: wp, jpkm1, rpi, ntsi, ntsj, ntei, ntej,   &  !  ocean variables
       &   e3t_1d, e3t_3d
    use par_planktom, only: jpzft, jpdia, jppft, jpoxy, jppo4, jpdin, jpfer,     &
      &   jpsil, jpbsi, jpbac, jpdoc, jppoc, jpgoc, jphoc, jpgon, jpsfe,         &
      &   jpbfe, jpufe, jpdsi, jpcal, jpara
# if defined key_trc_dms
    use par_planktom, only: jpdms, jpdmd
# endif
!
    integer, intent(in) :: Kbb
!
! local variables
    integer :: ji, jj, jk, jl, jm, jn
    integer :: jn0    !  first zooplankton grazing on zooplankton jm
    real(wp) :: xcond, phosph2, zoo2, dsil2, doc212, zgrdmp
    real(wp) :: bac212, bsil2, din2, iron2, phyto2
    real(wp) :: poc2(0:3), piron2(0:2)
    real(wp) :: consum, consump, nitrfac, zlosss, zprotec, zminc
    real(wp) :: zloszoo(jpzft)
    real(wp) :: zlosfe(0:2), zprzoo(jpzft)
    real(wp) :: gongoc, dgongoc
# if defined key_trc_dms
    real(wp) :: dmd212, dms212
# endif
!
#  include "domzgr_substitute.h90"
!
! minimum concentration for PFT biomass
    consum = 0
    zminc = 1.e-10_wp
!
! Vertical loop to pre-compute concentration changes of the (rapidly varying) tracers to prevent
! them falling below 0
! ----------------------------------------------------------------------------------------------
!
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
!
! sum the remineralisation rates for P (consump) and N:C:O (consum)
          consum = (1 - bactge(ji, jj, jk))*(remdoc(ji, jj, jk) + rempoc(ji, jj, jk)   &
             &   + remhoc(ji, jj, jk)) + resbac(ji, jj, jk)/3
!
          do jl = jpdia, jpdia + jppft - 1
            consum = consum + resphy(ji, jj, jk, jl, 1)
          end do
          do jm = 1, jpzft
            consum = consum + grarem(ji, jj, jk, jm)*rn_sigzoo(jm) + reszoo(ji, jj, jk, jm)
          end do
          consump = consum + (1 - bactge(ji, jj, jk))*remgon(ji, jj, jk)*ratc2n
          consum = consum + (1 - bactge(ji, jj, jk))*remgoc(ji, jj, jk)
!
! calculate the fraction of remineralisation that is supported by nitrate
          nitrfac = max(-0.5_wp, (rn_denno3 - tr(ji, jj, jk, jpoxy, Kbb))     &
        &   /(2*rn_denno3 + tr(ji, jj, jk, jpoxy, Kbb)))
          nitrfac = (sin(nitrfac*rpi) + 1)/2
!
! C122N16H120 + 172 O2 -> 122 CO2 + 52 H2O + 16 HNO3
! 0.8 HNO3 -> 0.4 N2 + O2 + 0.4 H2O  (0.8 = 1/1.25)
          delo2(ji, jj, jk) = rato2c*consum*(1 - nitrfac)
          denitr(ji, jj, jk) = 0.8_wp*(rato2c*consum - delo2(ji, jj, jk))
!
! Evolution of PO4
! ----------------
!
          zlosss = max(bactge(ji, jj, jk)*(remgoc(ji, jj, jk) - remgon(ji, jj, jk)*ratc2n), 0._wp)
!
          do jl = jpdia, jpdia + jppft - 1
            zlosss = zlosss + prophy(ji, jj, jk, jl, 1) + docphy(ji, jj, jk, jl)
          end do
!
          phosph2 = tr(ji, jj, jk, jppo4, Kbb) + consump + deppo4(ji, jj, jk)
!
! Nullity test for PO4
! --------------------
!
          zprotec = max(0._wp, min(1._wp, (phosph2 - 1e-10_wp)/(zlosss + rtrn)))
          do jl = jpdia, jpdia + jppft - 1
            prophy(ji, jj, jk, jl, 1) = prophy(ji, jj, jk, jl, 1)*zprotec
            docphy(ji, jj, jk, jl) = docphy(ji, jj, jk, jl)*zprotec
          end do
          remgoc(ji, jj, jk) = remgoc(ji, jj, jk)*zprotec
!
! Evolution of DIN
! ----------------
!
          din2 = tr(ji, jj, jk, jpdin, Kbb) + consump*ratn2c + depnit(ji, jj, jk) &
                 + atmdin(ji, jj, jk) - 1e-10_wp
!
          zlosss = max(bactge(ji, jj, jk)*(remgoc(ji, jj, jk)*ratn2c - remgon(ji, jj, jk)), 0._wp)
          do jl = jpdia, jpdia + jppft - 1
            zlosss = zlosss + (prophy(ji, jj, jk, jl, 1) + docphy(ji, jj, jk, jl))*ratn2c &
                     *dinpft(ji, jj, jk, jl)
          end do
!
! Nullity test for DIN
! --------------------
!
          zprotec = max(0._wp, min(1._wp, din2/(zlosss + rtrn)))
          do jl = jpdia, jpdia + jppft - 1
            prophy(ji, jj, jk, jl, 1) = prophy(ji, jj, jk, jl, 1)*zprotec
            docphy(ji, jj, jk, jl) = docphy(ji, jj, jk, jl)*zprotec
          end do
          remgoc(ji, jj, jk) = remgoc(ji, jj, jk)*zprotec
!
! if denitr > din2 + consum, decrease consum of (O2 + macronutrient)
          xcond = (0.5_wp + sign(0.5_wp, din2 - zlosss*zprotec - denitr(ji, jj, jk)))
          din2 = tr(ji, jj, jk, jpdin, Kbb) + depnit(ji, jj, jk) + atmdin(ji, jj, jk) &
                 - zlosss*zprotec - 1e-10_wp
          zprotec = max(xcond, min(1._wp, din2*(0.8_wp*rato2c)/            &
        &   ((0.8_wp*rato2c*ratc2n - 1)*denitr(ji, jj, jk) + rtrn)))
!
          remdoc(ji, jj, jk) = remdoc(ji, jj, jk)*zprotec
          rempoc(ji, jj, jk) = rempoc(ji, jj, jk)*zprotec
          remgoc(ji, jj, jk) = remgoc(ji, jj, jk)*zprotec
          remhoc(ji, jj, jk) = remhoc(ji, jj, jk)*zprotec
!
          do jn = 1, jpfoo
            jm = grizoo(1, jn)
            jl = grizoo(2, jn)
            grazoo(ji, jj, jk, jm, jl) = grazoo(ji, jj, jk, jm, jl)*zprotec
          end do
          do jl = jpdia, jpdia + jppft - 1
            do jm = 1, 3
              resphy(ji, jj, jk, jl, jm) = resphy(ji, jj, jk, jl, jm)*zprotec
            end do
          end do
          do jm = 1, jpzft
            reszoo(ji, jj, jk, jm) = reszoo(ji, jj, jk, jm)*zprotec
          end do
          resbac(ji, jj, jk) = resbac(ji, jj, jk)*zprotec
!
! Evolution of dissolved iron
! ---------------------------
!
          iron2 = tr(ji, jj, jk, jpfer, Kbb) + remsfe(ji, jj, jk) + rembfe(ji, jj, jk) &
                  + rbafer(ji, jj, jk) + irondep(ji, jj, jk) + depfer(ji, jj, jk)
          do jl = jpdia, jpdia + jppft - 1
            iron2 = iron2 + resphy(ji, jj, jk, jl, 2)
          end do
          do jm = 1, jpzft
            iron2 = iron2 + grafer(ji, jj, jk, jm) + ferat3*reszoo(ji, jj, jk, jm)
          end do
          zlosss = ubafer(ji, jj, jk) + xscave(ji, jj, jk)
          do jl = jpdia, jpdia + jppft - 1
            zlosss = zlosss + prophy(ji, jj, jk, jl, 2)
          end do
!
! Nullity test for iron
! ---------------------
!
          zprotec = max(0._wp, min(1._wp, (iron2 - 1e-13_wp)/(zlosss + rtrn)))
          do jl = jpdia, jpdia + jppft - 1
            prophy(ji, jj, jk, jl, 1) = prophy(ji, jj, jk, jl, 1)*zprotec
            prophy(ji, jj, jk, jl, 2) = prophy(ji, jj, jk, jl, 2)*zprotec
            prophy(ji, jj, jk, jl, 3) = prophy(ji, jj, jk, jl, 3)*zprotec
          end do
          ubafer(ji, jj, jk) = ubafer(ji, jj, jk)*zprotec
!
! Evolution of phytoplankton
! --------------------------
!
          do jl = jpdia, jpdia + jppft - 1
            do jm = 1, 3
              phyto2 = tr(ji, jj, jk, jl + (jm - 1)*jppft, Kbb) + prophy(ji, jj, jk, jl, jm)    &
        &       - resphy(ji, jj, jk, jl, jm)
              do jn = 1, jpzft
                phyto2 = phyto2 - grazoo(ji, jj, jk, jn, jl)*stofoo(ji, jj, jk, jl, jm)
              end do
!
! Nullity test for phytoplankton
! ------------------------------
!
              xcond = (0.5_wp + sign(0.5_wp, phyto2))
              do jn = 1, jpzft
                grazoo(ji, jj, jk, jn, jl) = grazoo(ji, jj, jk, jn, jl)*xcond
              end do
              resphy(ji, jj, jk, jl, jm) = resphy(ji, jj, jk, jl, jm)*xcond
            end do
          end do
!
! Nullity test for SiO3
! ---------------------
!
          dsil2 = tr(ji, jj, jk, jpsil, Kbb) + remdsi(ji, jj, jk) + depsil(ji, jj, jk) &
                  + sidep(ji, jj, jk)
          zlosss = prorca3(ji, jj, jk)
          zprotec = max(0._wp, min(1._wp, (dsil2 - 1e-10_wp)/(zlosss + rtrn)))
          prorca3(ji, jj, jk) = prorca3(ji, jj, jk)*zprotec
!
! Evolution of biogenic silica in diatoms
! ---------------------------------------
!
          bsil2 = tr(ji, jj, jk, jpbsi, Kbb) + prorca3(ji, jj, jk) - losbsi(ji, jj, jk)
!
! Nullity test for biogenic silica in diatoms
! -------------------------------------------
!
          xcond = (0.5_wp + sign(0.5_wp, bsil2))
          losbsi(ji, jj, jk) = losbsi(ji, jj, jk)*xcond
!
! Evolution of microzooplankton
! -----------------------------
!
          zloszoo = 0
# if ! defined key_trc_foram
          zloszoo(jpzft - 1) = torgel(ji, jj, jk)
# endif
          zloszoo(jpzft) = torcru(ji, jj, jk)
          do jm = 1, jpzft
            zoo2 = tr(ji, jj, jk, jpbac + jm, Kbb) + mgezoo(ji, jj, jk, jm)*grazoc(ji, jj, jk, jm)
            zloszoo(jm) = zloszoo(jm) + reszoo(ji, jj, jk, jm)
! foram zooplankton are only grazed by larger zooplankton
# if defined key_trc_foram
            jn0 = jm + 1
# else
            jn0 = 1
# endif
            do jn = jn0, jpzft
              zloszoo(jm) = zloszoo(jm) + grazoo(ji, jj, jk, jn, jpbac + jm)
            end do
!
! Nullity test for zooplankton
! ----------------------------
!
            zprzoo(jm) = max(0._wp, min(1._wp, (zoo2 - zminc)/(zloszoo(jm) + rtrn)))
            reszoo(ji, jj, jk, jm) = reszoo(ji, jj, jk, jm)*zprzoo(jm)
            do jn = jn0, jpzft
              grazoo(ji, jj, jk, jn, jpbac + jm) = grazoo(ji, jj, jk, jn, jpbac + jm)*zprzoo(jm)
            end do
          end do
# if ! defined key_trc_foram
          torgel(ji, jj, jk) = torgel(ji, jj, jk)*zprzoo(jpzft - 1)
# endif
          torcru(ji, jj, jk) = torcru(ji, jj, jk)*zprzoo(jpzft)
!
! Nullity test for DOC
! --------------------
!
          doc212 = tr(ji, jj, jk, jpdoc, Kbb) + depdoc(ji, jj, jk) + resbac(ji, jj, jk)/3
          do jm = 1, jpzft
            doc212 = doc212 + grarem(ji, jj, jk, jm)*(1 - rn_sigzoo(jm))
          end do
!
          zlosss = remdoc(ji, jj, jk) + xaggdoc(ji, jj, jk) + xaggdoc2(ji, jj, jk)
          zprotec = max(0._wp, min(1._wp, (doc212 - 1e-10_wp)/(zlosss + rtrn)))
!
          remdoc(ji, jj, jk) = remdoc(ji, jj, jk)*zprotec
          xaggdoc(ji, jj, jk) = xaggdoc(ji, jj, jk)*zprotec
          xaggdoc2(ji, jj, jk) = xaggdoc2(ji, jj, jk)*zprotec
!
! Nullity test for bacteria
! -------------------------
          bac212 = tr(ji, jj, jk, jpbac, Kbb) &
                   + bactge(ji, jj, jk)*(remdoc(ji, jj, jk) + rempoc(ji, jj, jk) &
                                         + remgoc(ji, jj, jk) + remhoc(ji, jj, jk))

          zlosss = resbac(ji, jj, jk)
          do jm = 1, jpzft
            zlosss = zlosss + grazoo(ji, jj, jk, jm, jpbac)
          end do
          zprotec = max(0._wp, min(1._wp, (bac212 - 1e-10_wp)/(zlosss + rtrn)))

          resbac(ji, jj, jk) = resbac(ji, jj, jk)*zprotec
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jpbac) = grazoo(ji, jj, jk, jm, jpbac)*zprotec
          end do

! Evolution of all POC
! --------------------

          poc2(0) = tr(ji, jj, jk, jppoc, Kbb) - rempoc(ji, jj, jk) - xagg(ji, jj, jk) &
                    + xaggdoc(ji, jj, jk) + deppoc(ji, jj, jk) &
                    + (snkpoc(ji, jj, jk) - snkpoc(ji, jj, jk + 1))/e3t_0(ji, jj, jk) &
                    + resbac(ji, jj, jk)/3

          zgrdmp = xagg(ji, jj, jk) + xaggdoc2(ji, jj, jk)
          poc2(1) = tr(ji, jj, jk, jpgoc, Kbb) - remgoc(ji, jj, jk) + zgrdmp &
                    + (snkgoc(ji, jj, jk) - snkgoc(ji, jj, jk + 1))/e3t_0(ji, jj, jk)
          poc2(2) = tr(ji, jj, jk, jphoc, Kbb) + snkhoc(ji, jj, jk)/e3t_0(ji, jj, jk)
# if ! defined key_trc_foram
          poc2(ngochoc) = poc2(ngochoc) + torgel(ji, jj, jk) + torcru(ji, jj, jk)
# else
          poc2(ngochoc) = poc2(ngochoc) + torcru(ji, jj, jk)
# endif
          do jm = 1, jpzft
            poc2(nn_sizzoo(jm)) = poc2(nn_sizzoo(jm)) + grapoc(ji, jj, jk, jm)
            poc2(0) = poc2(0) - grazoo(ji, jj, jk, jm, jppoc)
            poc2(1) = poc2(1) - grazoo(ji, jj, jk, jm, jpgoc)
          end do
!
! Nullity test for GOC
! --------------------
!
          xcond = (0.5_wp + sign(0.5_wp, poc2(1)))
          snkgoc(ji, jj, jk + 1) = snkgoc(ji, jj, jk + 1)*xcond
          snkgon(ji, jj, jk + 1) = snkgon(ji, jj, jk + 1)*xcond
          remgoc(ji, jj, jk) = remgoc(ji, jj, jk)*xcond
          remgon(ji, jj, jk) = remgon(ji, jj, jk)*xcond
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jpgoc) = grazoo(ji, jj, jk, jm, jpgoc)*xcond
          end do
!
! Evolution of HOC
! ----------------
!
          zlosss = remhoc(ji, jj, jk) + snkhoc(ji, jj, jk + 1)/e3t_0(ji, jj, jk)
          do jm = 1, jpzft
            zlosss = zlosss + grazoo(ji, jj, jk, jm, jphoc)
          end do
!
! Nullity test for HOC
! --------------------
!
          zprotec = max(0._wp, min(1._wp, (poc2(2) - zminc)/(zlosss + rtrn)))
          snkhoc(ji, jj, jk + 1) = snkhoc(ji, jj, jk + 1)*zprotec
          remhoc(ji, jj, jk) = remhoc(ji, jj, jk)*zprotec
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jphoc) = grazoo(ji, jj, jk, jm, jphoc)*zprotec
          end do
!
! Evolution of GON
! ----------------
!
          poc2(3) = tr(ji, jj, jk, jpgon, Kbb) - remgon(ji, jj, jk) + zgrdmp*ratn2c + &
                    (snkgon(ji, jj, jk) - snkgon(ji, jj, jk + 1))/e3t_0(ji, jj, jk)
          gongoc = tr(ji, jj, jk, jpgon, Kbb)/max(tr(ji, jj, jk, jpgoc, Kbb), rtrn)
          dgongoc = gongoc - ratn2c
!
          do jm = nn_gonmin, nn_gonmax
            poc2(3) = poc2(3) + real(nn_sizzoo(jm), wp)*(grapoc(ji, jj, jk, jm)*ratn2c   &
               &     + grazoo(ji, jj, jk, jm, jpgoc)*rn_unazoo(jm)*dgongoc)
          end do
          do jm = 1, jpzft
            poc2(3) = poc2(3) - grazoo(ji, jj, jk, jm, jpgoc)*gongoc
          end do
          xcond = (0.5_wp + sign(0.5_wp, poc2(3)))
          snkgon(ji, jj, jk + 1) = snkgon(ji, jj, jk + 1)*xcond
          remgon(ji, jj, jk) = remgon(ji, jj, jk)*xcond
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jpgoc) = grazoo(ji, jj, jk, jm, jpgoc)*xcond
          end do
!
! Nullity test for POC
! --------------------
!
          xcond = (0.5_wp + sign(0.5_wp, poc2(0)))
          snkpoc(ji, jj, jk + 1) = snkpoc(ji, jj, jk + 1)*xcond
          rempoc(ji, jj, jk) = rempoc(ji, jj, jk)*xcond
          xagg(ji, jj, jk) = xagg(ji, jj, jk)*xcond
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jppoc) = grazoo(ji, jj, jk, jm, jppoc)*xcond
          end do
!
! Evolution of small biogenic iron
! --------------------------------
!
          piron2(0) = tr(ji, jj, jk, jpsfe, Kbb) + ferat3*deppoc(ji, jj, jk) - remsfe(ji, jj, jk) &
                      - xaggfe(ji, jj, jk) + &
                      (snksfe(ji, jj, jk) - snksfe(ji, jj, jk + 1))/e3t_0(ji, jj, jk)
          piron2(1) = tr(ji, jj, jk, jpbfe, Kbb) - rembfe(ji, jj, jk) + xaggfe(ji, jj, jk) &
                      + (snkbfe(ji, jj, jk) - snkbfe(ji, jj, jk + 1))/e3t_0(ji, jj, jk)
          piron2(2) = tr(ji, jj, jk, jpufe, Kbb) + snkufe(ji, jj, jk)/e3t_0(ji, jj, jk)
# if ! defined key_trc_foram
          piron2(ngochoc) = piron2(ngochoc) + ferat3*torgel(ji, jj, jk) + ferat3*torcru(ji, jj, jk)
# else
          piron2(ngochoc) = piron2(ngochoc) + ferat3*torcru(ji, jj, jk)
# endif
          zlosfe(2) = remufe(ji, jj, jk) + snkufe(ji, jj, jk + 1)/e3t_0(ji, jj, jk)
          do jm = 1, jpzft
            piron2(0) = piron2(0) - grazoo(ji, jj, jk, jm, jppoc)*stofoo(ji, jj, jk, jppoc, 2)
            zlosfe(2) = zlosfe(2) + grazoo(ji, jj, jk, jm, jphoc)*stofoo(ji, jj, jk, jphoc, 2)
            piron2(nn_sizzoo) = piron2(nn_sizzoo) + rn_unazoo(jm)*grazof(ji, jj, jk, jm)
          end do
!
! Nullity test for small biogenic iron
! ------------------------------------
!
          xcond = (0.5_wp + sign(0.5_wp, piron2(0)))
          snksfe(ji, jj, jk + 1) = snksfe(ji, jj, jk + 1)*xcond
          remsfe(ji, jj, jk) = remsfe(ji, jj, jk)*xcond
          xaggfe(ji, jj, jk) = xaggfe(ji, jj, jk)*xcond
!
! Evolution of big biogenic iron
! ------------------------------
!
          do jl = jpdia, jpdia + jppft - 1
            piron2(1) = piron2(1) + rn_unazoo(2)*grazoo(ji, jj, jk, 2, jl)*stofoo(ji, jj, jk, jl, 2)
          end do
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jppoc) = grazoo(ji, jj, jk, jm, jppoc)*xcond
            piron2(1) = piron2(1) - grazoo(ji, jj, jk, jm, jpgoc)*stofoo(ji, jj, jk, jpgoc, 2)
          end do
!
! Nullity test for big biogenic iron
! ----------------------------------
!
          xcond = (0.5_wp + sign(0.5_wp, piron2(1)))
          snkbfe(ji, jj, jk + 1) = snkbfe(ji, jj, jk + 1)*xcond
          rembfe(ji, jj, jk) = rembfe(ji, jj, jk)*xcond
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jpgoc) = grazoo(ji, jj, jk, jm, jpgoc)*xcond
          end do

          ! Nullity test for huge biogenic iron
          ! -----------------------------------

          zprotec = max(0._wp, min(1._wp, (piron2(2) - rtrn)/(zlosfe(2) + rtrn)))
          remufe(ji, jj, jk) = remufe(ji, jj, jk)*zprotec
          snkufe(ji, jj, jk + 1) = snkufe(ji, jj, jk + 1)*zprotec
          do jm = 1, jpzft
            grazoo(ji, jj, jk, jm, jphoc) = grazoo(ji, jj, jk, jm, jphoc)*zprotec
          end do

          ! Evolution of sinking biogenic silica
          ! ------------------------------------

          dsil2 = tr(ji, jj, jk, jpdsi, Kbb) + losbsi(ji, jj, jk) &
                  + snkdsi(ji, jj, jk)/e3t_0(ji, jj, jk)
          zlosss = remdsi(ji, jj, jk) + snkdsi(ji, jj, jk + 1)/e3t_0(ji, jj, jk)
!
! Nullity test for sinking biogenic silica
! ----------------------------------------
!
          zprotec = max(0._wp, min(1._wp, (dsil2 - 1e-10_wp)/(zlosss + rtrn)))
          snkdsi(ji, jj, jk + 1) = snkdsi(ji, jj, jk + 1)*zprotec
          remdsi(ji, jj, jk) = remdsi(ji, jj, jk)*zprotec
!
! Protection of CaCO3 concentration
! ---------------------------------
!
          snkcal(ji, jj, jk + 1) = min(tr(ji, jj, jk, jpcal, Kbb), &
                                       snkcal(ji, jj, jk + 1)/e3t_0(ji, jj, jk + 1)) &
                                   *e3t_0(ji, jj, jk + 1)
          snkara(ji, jj, jk + 1) = min(tr(ji, jj, jk, jpara, Kbb), &
                                       snkara(ji, jj, jk + 1)/e3t_0(ji, jj, jk + 1)) &
                                   *e3t_0(ji, jj, jk + 1)
# if defined key_trc_dms
!
! Protection of DMS(Pd)
! ---------------------
!
          dmd212 = tr(ji, jj, jk, jpdmd, Kbb) + prodmd(ji, jj, jk)
          zlosss = degdmd(ji, jj, jk)
          zprotec = max(0._wp, min(1._wp, (dmd212 - 1.e-12_wp)/(zlosss + rtrn)))
!
          if (zprotec > 1 - 1.e-12_wp .or. zprotec < 1 + 1.e-12_wp) dmd_snkcount = dmd_snkcount + 1
!
          degdmd(ji, jj, jk) = degdmd(ji, jj, jk)*zprotec
          dmddms(ji, jj, jk) = dmddms(ji, jj, jk)*zprotec
!
          dms212 = tr(ji, jj, jk, jpdms, Kbb) + prodms(ji, jj, jk) + dmddms(ji, jj, jk)
          zlosss = degdms(ji, jj, jk)
          zprotec = max(0._wp, min(1._wp, (dms212 - 1.e-12_wp)/(zlosss + rtrn)))
          degdms(ji, jj, jk) = degdms(ji, jj, jk)*zprotec
!
          if (zprotec > 1 - 1.e-12_wp .or. zprotec < 1 + 1.e-12_wp) dms_snkcount = dms_snkcount + 1
# endif
        end do
      end do
    end do
!
   !!======================================================================
  end subroutine prevent_negativity
end module bgcnul
