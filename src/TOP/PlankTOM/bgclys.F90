SUBROUTINE bgclys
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
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!                  Scarborough, J. (1958) Numerical Mathematial Analysis.
   !!                  Oxford University Press, London, 4th Ed., 576 pp..
   !!
   !!----------------------------------------------------------------------
   !!
   !!    VARIABLE        TYPE          PURPOSE
   !!    --------        ------        --------
   !!
   !!    *NYEAR*         INETGER       counts timesteps (years) of integration
   !!    *KITTER*        INTEGER       sets upper limit for number of iterations to determine
   !!                                  [CO3--] and [H+]
   !!    *AKW*           REAL          approximate value of ionic product of water
   !!    *H*             REAL          [H+], dummy variable
   !!    *ALKA*          REAL          given alkalinity [EQV/L], dummy variable
   !!    *C*             REAL          given [SUM(12C)O2] [MOLE/L], dummy variable
   !!    *A*             REAL          alkalinity [EQV/L] as function of [CO3--] and [H+], dummy var
   !!    *DELCO3*        REAL          deviation of actual CaCO3 concentration from saturation value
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
#
#if defined key_planktom && key_top
!
! parameters and commons
   USE trp_trc
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: Kmm
   INTEGER :: ji, jj, jk, jn, kitter
   REAL    :: a, ah2, alka, bot, c, delco3, h, omeara, omecal, remara, remco3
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
      kitter = 10       !  set max number of iterations
!
      DO jn = 1, kitter
!
! compute [H+] concentrations
! ---------------------------
!
        DO jk = 1, jpkm1
          DO jj = 2, jpj-1
            DO ji = 2, jpi-1
              bot  = borat(ji,jj,jk)             !  set dummy variable for total borate
              h    = amax1(hi(ji,jj,jk),1.E-10)  !  set dummy variable for [H+]
              alka = trn(ji,jj,jk,jptal)         !  set dummy variable for [ALK]GIVEN
              c    = trn(ji,jj,jk,jpdic)         !                and [SUM(CO2)]GIVEN
!
! calculate carbonate alkalinity
! ------------------------------
!
              A = alka-(akw3(ji,jj,jk)/h-h+bot/(1.+h/akb3(ji,jj,jk)))
!
! calculate [H+]
! --------------
!
              ah2 = sqrt((c-a)**2+4.*(a*ak23(ji,jj,jk)/ak13(ji,jj,jk))*(2*c-a))
              ah2 = 0.5*ak13(ji,jj,jk)/a*((c-a)+ah2)
!
              hi(ji,jj,jk) = ah2
# if defined key_trc_piic
!
! calculate the pre-industrial component of H+ concentration
! ----------------------------------------------------------
!
              h   = amax1(pihi(ji,jj,jk),1.E-10)
              c   = trn(ji,jj,jk,jppiic)
              A   = alka-(akw3(ji,jj,jk)/h-h+bot/(1.+h/akb3(ji,jj,jk)))
              ah2 = sqrt((c-a)**2+4.*(a*ak23(ji,jj,jk)/ak13(ji,jj,jk))*(2*c-a))
              ah2 = 0.5*ak13(ji,jj,jk)/a*((c-a)+ah2)
!
              pihi(ji,jj,jk) = ah2
# endif
            END DO
          END DO
        END DO
      END DO
!
! compute [CO3--] and [HCO3-] concentrations
! ------------------------------------------
!
      DO jk = 1, jpkm1
        DO jj = 2, jpj-1
          DO ji = 2, jpi-1
            bot = borat(ji,jj,jk)
            A   = trn(ji,jj,jk,jptal)-(akw3(ji,jj,jk)/hi(ji,jj,jk)   &
      &          -hi(ji,jj,jk)+bot/(1.+hi(ji,jj,jk)/akb3(ji,jj,jk)))
!
            co3(ji,jj,jk)  = a/(2.+hi(ji,jj,jk)/ak23(ji,jj,jk))
            hco3(ji,jj,jk) = a/(1.+2.*ak23(ji,jj,jk)/hi(ji,jj,jk))
!!
!!---------------------------------------------------------------------
!! 3. Calculate degree of CaCO3 saturation and corresponding dissolution
!!    of CaCO3 (be aware of mgCO3)
!!---------------------------------------------------------------------
!!
            omecal = co3(ji,jj,jk)*calcon/aksp(ji,jj,jk)
!
! amount of CaCO3 (12C) that re-enters solution (according to this formulation, some particulate
! CaCO3 also gets dissolved even nof the case of oversaturation)
!
!   WHEN YOU CHANGE THIS CHANGE THE SEDIMENT MODEL IN BGCBIO AS WELL
! --------------------------------------------------------------
!
            remco3 = max(trn(ji,jj,jk,jpcal)*rn_lyscal/rjjss*(1.-omecal),0.)**rn_lyoco3
            remco3 = min(trn(ji,jj,jk,jpcal)*rfactr,remco3)
!
! change of [ALK], particulate [CaCO3], and DIC due to CaCO3 dissolution
! (note the absense of rfact/raajj)
! ----------------------------------------------------------------
!
            trn(ji,jj,jk,jpcal) = trn(ji,jj,jk,jpcal)-remco3*rfact
!
            omeara = co3(ji,jj,jk)*calcon/aksara(ji,jj,jk)
            remara = max(trn(ji,jj,jk,jpara)*rn_lysara/rjjss*(1.-omeara),0.)**rn_lyoco3
            remara = min(trn(ji,jj,jk,jpara)*rfactr,remara)
!
            trn(ji,jj,jk,jpara) = trn(ji,jj,jk,jpara)-remara*rfact
            trn(ji,jj,jk,jptal) = trn(ji,jj,jk,jptal)+2.*(remco3+remara)*rfact
            trn(ji,jj,jk,jpdic) = trn(ji,jj,jk,jpdic)+(remco3+remara)*rfact
# if defined key_trc_piic
!
! ignore the fact that preindustrial dissolution is slightly lower because including it would
! necessitate including preindustrial state variables for jptal, jpcal, and jpara
            trn(ji,jj,jk,jppiic) = trn(ji,jj,jk,jppiic)+(remco3+remara)*rfact
# endif
            discarb(ji,jj,jk) = (remco3+remara)*1e3
          END DO
        END DO
      END DO
#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgclys
