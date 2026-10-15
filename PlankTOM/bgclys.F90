module bgclys
  implicit none(type, external)

  private

  public compute_caco3_variables

contains
  subroutine compute_caco3_variables(Kbb, Krhs)

    ! begin-doc
   !!======================================================================
   !!                       ***  ROUTINE bgclys  ***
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
   !!   Purpose     :  calculates degree of calcite saturation in the water column
   !!                  dissolution/precipiation of CaCO2 and loss of CaCO3 to the CaCO3 sediment
   !!                  pool
   !!
   !!   Method      :  [H+] and [CO3--] for the actual time step are calculated by Newton-Raphson
   !!                  iteration (e.g. Scarborough, 1958)
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Scarborough, J. (1958) Numerical Mathematial Analysis.
   !!                  Oxford University Press, London, 4th Ed., 576 pp..
   !!
   !!----------------------------------------------------------------------
   !!
   !!    VARIABLE        TYPE          PURPOSE
   !!    --------        ------        --------
   !!
   !!    *NYEAR*         INTEGER       counts timesteps (years) of integration
   !!    *KITTER*        INTEGER       sets upper limit for number of iterations to determine
   !!                                  [CO3--] and [H+]
   !!    *AKW*           REAL          approximate value of ionic product of water
   !!    *H*             REAL          [H+], dummy variable
   !!    *ALKA*          REAL          given alkalinity [EQV/L], dummy variable
   !!    *C*             REAL          given [SUM(12C)O2] [MOLE/L], dummy variable
   !!    *A*             REAL          alkalinity [EQV/L] as function of [CO3--] and [H+], dummy var
   !!    *UNDSAT*        REAL          undersaturation of CaCO3 (e.g. 3 = threefold)
   !!    *EXCE14*        REAL          supersaturation in Ca(14C)O3 (e.g. 3 = threefold)
   !!    *DISP14*        REAL          fraction of CaCO3 (14C) that is dissolved
   !!    *EXCE13*        REAL          supersaturation in Ca(13C)O3 (e.g. 3 = threefold)
   !!    *DISP13*        REAL          fraction of CaCO3 (13C) that is dissolved
   !!    *SEDLOS*        REAL          fraction of CaCO3 in the bottom water layer lost to the
   !!                                  CaCO3 sediment pool
   !!    *SEDLOI*        REAL          fraction of CaCO3 in the bottom water layer which remains in
   !!                                  the water column
   !!
   !!---------------------------------------------------------------------
    ! end-doc
!
! parameters and commons
    use trp_trc, only: tr    !  passive tracers
    use sms_planktom, only: borat, hi, co3, hco3, akw3, akb3, ak13, ak23,   &  !  sms trends
       &   aksp, aksara, discarb, calcon, rn_lyscal, rn_lysara, rn_lyoco3,  &
       &   rjjss, rfactr
# if defined key_trc_piic
    use sms_planktom, only: pihi
# endif
    use oce_trc, only: wp, jpkm1, ntsi, ntsj, ntei, ntej    !  Ocean variables
    use par_planktom, only: jptal, jpdic, jpcal, jpara
# if defined key_trc_piic
    use par_planktom, only: jppiic
# endif
!
    integer, intent(in) :: Kbb, Krhs
!
! local variables
    integer :: ji, jj, jk, jn

    ! set max number of iterations
    integer, parameter :: kitter = 10
    real(wp) :: a, ah2, ah3, alka, bot, c, h, omeara, omecal, remara, remco3
!!
!!---------------------------------------------------------------------
!! 2. Iteration to determine [CO3--] and [H+]
!!---------------------------------------------------------------------
!!
!!   Newton-Raphson method: the values of [sum(CO2)] and [ALK] are given, desired roots of [CO3--]
!!   and [H+] for that pair are determined by solving numerically the system of two nonlinear
!!   equations:
!!
!!     1) [ALK]GIVEN      - [ALK]([CO3--], [H+])      = 0 (=F)
!!     1) [SUM(CO2)]GIVEN - [SUM(CO2)]([CO3--], [H+]) = 0 (=GG)
!!
!!---------------------------------------------------------------------
!!
    do jn = 1, kitter
!
! compute [H+] concentrations
! ---------------------------
!
      do jk = 1, jpkm1
        do jj = ntsj, ntej
          do ji = ntsi, ntei
            bot = borat(ji, jj, jk)                 !  set dummy variable for total borate
            h = max(hi(ji, jj, jk), 1.e-10_wp)     !  set dummy variable for [H+]
            alka = tr(ji, jj, jk, jptal, Kbb)          !  set dummy variable for [ALK]GIVEN
            c = tr(ji, jj, jk, jpdic, Kbb)          !                and [SUM(CO2)]GIVEN
!
! calculate carbonate alkalinity
! ------------------------------
!
            a = alka - (akw3(ji, jj, jk)/h - h + bot/(1 + h/akb3(ji, jj, jk)))
!
! calculate [H+]
! --------------
!
            ah2 = sqrt((c - a)**2 + 4*(a*ak23(ji, jj, jk)/ak13(ji, jj, jk))*(2*c - a))
            ah3 = 0.5_wp*ak13(ji, jj, jk)/a*((c - a) + ah2)
!
            hi(ji, jj, jk) = ah3
!
# if defined key_trc_piic
!
! calculate the pre-industrial component of H+ concentration
! ----------------------------------------------------------
!
            h = max(pihi(ji, jj, jk), 1.e-10_wp)
            c = tr(ji, jj, jk, jppiic, Kbb)
            a = alka - (akw3(ji, jj, jk)/h - h + bot/(1 + h/akb3(ji, jj, jk)))
            ah2 = sqrt((c - a)**2 + 4*(a*ak23(ji, jj, jk)/ak13(ji, jj, jk))*(2*c - a))
            ah3 = 0.5_wp*ak13(ji, jj, jk)/a*((c - a) + ah2)
!
            pihi(ji, jj, jk) = ah3
# endif
          end do
        end do
      end do
    end do
!
! compute [CO3--] and [HCO3-] concentrations
! ------------------------------------------
!
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          bot = borat(ji, jj, jk)
          a = tr(ji, jj, jk, jptal, Kbb) - (akw3(ji, jj, jk)/hi(ji, jj, jk)       &
        &      - hi(ji, jj, jk) + bot/(1 + hi(ji, jj, jk)/akb3(ji, jj, jk)))
!
          co3(ji, jj, jk) = a/(2 + hi(ji, jj, jk)/ak23(ji, jj, jk))
          hco3(ji, jj, jk) = a/(1 + 2*ak23(ji, jj, jk)/hi(ji, jj, jk))
!!
!!---------------------------------------------------------------------
!! 3. Calculate degree of CaCO3 saturation and corresponding dissolution
!!    of CaCO3 (be aware of mgCO3)
!!---------------------------------------------------------------------
!!
          omecal = co3(ji, jj, jk)*calcon/aksp(ji, jj, jk)
!
! amount of CaCO3 (12C) that re-enters solution (according to this formulation, some particulate
! CaCO3 also gets dissolved even nof the case of oversaturation)
!
!   WHEN YOU CHANGE THIS CHANGE THE SEDIMENT MODEL IN BGCBIO AS WELL
! --------------------------------------------------------------
!
          remco3 = max(tr(ji, jj, jk, jpcal, Kbb)*rn_lyscal/rjjss*(1 - omecal), 0._wp)**rn_lyoco3
          remco3 = min(tr(ji, jj, jk, jpcal, Kbb)*rfactr, remco3)
!
! change of [ALK], particulate [CaCO3], and DIC due to CaCO3 dissolution
! (note the absense of rfact/raajj)
! ----------------------------------------------------------------
!
          tr(ji, jj, jk, jpcal, Krhs) = tr(ji, jj, jk, jpcal, Krhs) - remco3
!
          omeara = co3(ji, jj, jk)*calcon/aksara(ji, jj, jk)
          remara = max(tr(ji, jj, jk, jpara, Kbb)*rn_lysara/rjjss*(1 - omeara), 0._wp)**rn_lyoco3
          remara = min(tr(ji, jj, jk, jpara, Kbb)*rfactr, remara)
!
          tr(ji, jj, jk, jpara, Krhs) = tr(ji, jj, jk, jpara, Krhs) - remara
          tr(ji, jj, jk, jptal, Krhs) = tr(ji, jj, jk, jptal, Krhs) + 2*(remco3 + remara)
          tr(ji, jj, jk, jpdic, Krhs) = tr(ji, jj, jk, jpdic, Krhs) + (remco3 + remara)
# if defined key_trc_piic
!
! ignore the fact that preindustrial dissolution is slightly lower because including it would
! necessitate including preindustrial state variables for jptal, jpcal, and jpara
          tr(ji, jj, jk, jppiic, Krhs) = tr(ji, jj, jk, jppiic, Krhs) + (remco3 + remara)
# endif
          discarb(ji, jj, jk) = (remco3 + remara)*1000
        end do
      end do
    end do
!
   !!======================================================================
  end subroutine compute_caco3_variables
end module bgclys
