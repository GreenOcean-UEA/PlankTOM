module bgclos
        implicit none(type, external)

        private

        public compute_loss_terms

        contains
SUBROUTINE compute_loss_terms(Kbb)

   ! begin-doc
   !!======================================================================
   !!                       ***  ROUTINE bgclos  ***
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
   !!   Purpose     :  calculate loss terms of all plankton
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Vogt et al., (2010) doi:10.1029/2009JC00552
   !!
   !!                  Buitenhuis et al., (2019) doi:10.1029/2018GB006110
   !!
   !!                  Wright et al., (2021) doi:10.5194/bg-18-1291-2021
   !!
   !!                  Le Quere et al., Biogeosciences (2016)
   !!
   !!----------------------------------------------------------------------
   ! end-doc
!
! parameters and commons
   USE trp_trc, only: tr, rtrn    !  passive tracers
   USE sms_planktom, only: jpfoo, nn_morsqu, rn_gramin, rn_grazoo, rn_grkzoo,      &  !  sms trends
      &   rn_reszoo, rn_retzoo, rn_resphy, rn_mumpft, rn_ggezoo, rn_unazoo,        &
      &   rn_morcru, rn_motcru, rn_mokcru, rn_morgel, rn_motgel, rn_mokgel,        &
      &   rn_kmfphy, rn_kmnphy, prfzoo, grizoo, tgfunc, tsnbio, stofoo, resphy,    &
      &   reszoo, grazoo, grazoc, grazof, grapoc, grarem, grafer, mgezoo, losbsi,  &
      &   torcru, torgel, ferat3, minfer, rjjss, rfact, zstre1
# if defined key_trc_dms
   USE sms_planktom, only: dmspp, prodmd, prodms, rphdmd, rn_etomax,   &
      &   rn_rphdmd, rn_assdms, rn_rdddms, rn_xpldmd
   USE trc, only: etot
# endif
   USE oce_trc, only: wp, jpkm1, tmask, fr_i, ntsi, ntsj, ntei, ntej    !  ocean variables
    use par_planktom, only: jpbsi, jpcru, jpgel, jppro, jppoc, jpdia, jppft,   &
      &   jphoc, jpbac, jpzft, jpfer, jpdin
!
! local variables
   INTEGER, INTENT(in) :: Kbb
   INTEGER :: ji, jj, jk, jl, jm, jn
   REAL(wp) :: cmpfoo(jppoc:jpdia+jppft-1)
   REAL(wp) :: compabio
   REAL(wp) :: stosil
   REAL(wp) :: graze(jpzft), zdenom(jpzft), zprozoo(jpzft)
!
! local dgom variables
   REAL(wp) :: zlosphy
   REAL(wp) :: zgrdmp, zstre2, zstre3
!
! Initialisation of variables
! ----------------------------
!
# if defined key_trc_dms
      dmspp  = 0
      prodmd = 0
      prodms = 0
# endif
      grazoc = 0
      grazof = 0
!!
!! ------------------------------------------------------------
!! Big loop to compute the various sink and source terms for phytoplankton, zooplankton and
!! organic matter reservoirs
!! ------------------------------------------------------------
!!
! no grazing if concentration goes below rn_gramin (Strom et al., MEPS 2000)
      DO jk = 1, jpkm1
      DO jj = ntsj, ntej
      DO ji = ntsi, ntei
!
! protect plankton from extinction
        DO jl = jppoc, jpdia+jppft-1
          cmpfoo(jl) = max((tr(ji,jj,jk,jl,Kbb)-rn_gramin),0._wp)
        END DO
!
! Si to C ratio of diatoms
        stosil = tr(ji,jj,jk,jpbsi,Kbb)/(tr(ji,jj,jk,jpdia,Kbb)+rtrn)
!
! iron to C ratio of POC and GOC
        DO jl = jppoc, jphoc
          stofoo(ji,jj,jk,jl,2) = tr(ji,jj,jk,jl-3,Kbb)/max(tr(ji,jj,jk,jl,Kbb),rtrn)
        END DO
!
! Respiration rates of phytoplankton as a fraction of growth
!-----------------------------------------------------------
!
        DO jl = jpdia, jpdia+jppft-1
          zlosphy = rn_resphy(jl)*rn_mumpft(jl)*tgfunc(ji,jj,jk,jl)
          resphy(ji,jj,jk,jl,1) = zlosphy*cmpfoo(jl)/rjjss*rfact*tmask(ji,jj,jk)
          resphy(ji,jj,jk,jl,2) = resphy(ji,jj,jk,jl,1)*stofoo(ji,jj,jk,jl,2)
          resphy(ji,jj,jk,jl,3) = resphy(ji,jj,jk,jl,1)*stofoo(ji,jj,jk,jl,3)
        END DO
!
! respiration in Si units
        losbsi(ji,jj,jk) = resphy(ji,jj,jk,jpdia,1)*stosil
!
        DO jm = 1, jpzft
!
! respiration rates of zooplankton
          reszoo(ji,jj,jk,jm) = rn_reszoo(jm)*rn_retzoo(jm)**tsnbio(ji,jj,jk,1)     &
      &     /rjjss*rfact*cmpfoo(jpbac+jm)*tmask(ji,jj,jk)
!
! grazing rates of zooplankton as a function of temperature
          graze(jm) = rn_grazoo(jm)/rjjss*rfact*tmask(ji,jj,jk)*tgfunc(ji,jj,jk,jpbac+jm)
!
! compute denominator
          zdenom(jm) = rn_grkzoo(jm)
        END DO
!
        DO jn = 1, jpfoo
          jm = grizoo(1,jn)
          jl = grizoo(2,jn)
          zdenom(jm) = zdenom(jm)+prfzoo(jm,jl)*tr(ji,jj,jk,jl,Kbb)
        END DO
!
! Preference of zooplankton for Phyto and POC (Fasham et al. 1990)
!-----------------------------------------------------------------
!
        DO jm = 1, jpzft
          zprozoo(jm) = graze(jm)*tr(ji,jj,jk,jpbac+jm,Kbb)/zdenom(jm)
        END DO
!
        DO jn = 1, jpfoo
          jm = grizoo(1,jn)
          jl = grizoo(2,jn)
          grazoo(ji,jj,jk,jm,jl) = zprozoo(jm)*prfzoo(jm,jl)*cmpfoo(jl)
!
! total ingestion of each zooplankton
          grazoc(ji,jj,jk,jm) = grazoc(ji,jj,jk,jm)+grazoo(ji,jj,jk,jm,jl)
          grazof(ji,jj,jk,jm) = grazof(ji,jj,jk,jm)+grazoo(ji,jj,jk,jm,jl)*stofoo(ji,jj,jk,jl,2)
        END DO
!
! zooplankton model growth efficiency
!    - if meso food respiration is lower than basal respiration, increase GE
!    - if there's not enough iron in food, decrease GE
!
        DO jm = 1, jpzft
          mgezoo(ji,jj,jk,jm) = min(1-rn_unazoo(jm),rn_ggezoo(jm)+reszoo(ji,jj,jk,jm)/      &
      &     max(rtrn,grazoc(ji,jj,jk,jm)),grazof(ji,jj,jk,jm)*(1-rn_unazoo(jm))/            &
      &     max(grazoc(ji,jj,jk,jm)*ferat3,minfer))
!
! partition ingestion over fecal pelllets and respiration
          grapoc(ji,jj,jk,jm) = grazoc(ji,jj,jk,jm)*rn_unazoo(jm)
          grarem(ji,jj,jk,jm) = grazoc(ji,jj,jk,jm)*(1-mgezoo(ji,jj,jk,jm)-rn_unazoo(jm))
          grafer(ji,jj,jk,jm) = grazof(ji,jj,jk,jm)*(1-rn_unazoo(jm))                       &
      &     -ferat3*mgezoo(ji,jj,jk,jm)*grazoc(ji,jj,jk,jm)
!
! grazing on diatom Si
          losbsi(ji,jj,jk) = losbsi(ji,jj,jk)+grazoo(ji,jj,jk,jm,jpdia)*stosil
        END DO
# if defined key_trc_dms
!
! DMS cycle - production terms for DMS(Pd)
! ----------------------------------------
!
        zstre1(ji,jj,jk) = max(etot(ji,jj,jk)/rn_etomax, 0.3_wp)
!
        DO jl = jpdia, jpdia+jppft-1
          zstre2 = rn_kmfphy(jl)/(tr(ji,jj,jk,jpfer,Kbb)+ rn_kmfphy(jl))
!
! N stress
          zstre3 = rn_kmnphy(jl)/(tr(ji,jj,jk,jpdin,Kbb)+rn_kmnphy(jl))
          rphdmd(ji,jj,jk,jl) = min(max(zstre1(ji,jj,jk),zstre2,zstre3,0.3_wp),1._wp)*rn_rphdmd(jl)
!
          zgrdmp = 0
!
          DO jm = 1, jpzft
            zgrdmp = zgrdmp+grazoo(ji,jj,jk,jm,jl)                            &
      &       *(1-mgezoo(ji,jj,jk,jm)-rn_assdms(jm)*rn_unazoo(jm))
          END DO
!
          prodmd(ji,jj,jk) = prodmd(ji,jj,jk)+((1-rn_rdddms)*zgrdmp)*rphdmd(ji,jj,jk,jl)
          prodms(ji,jj,jk) = prodms(ji,jj,jk)+(rn_rdddms*zgrdmp+              &
      &     rn_xpldmd(jl)*rfact/rjjss*etot(ji,jj,jk)/rn_etomax*               &
      &     tr(ji,jj,jk,jl,Kbb))*rphdmd(ji,jj,jk,jl)
          dmspp(ji,jj,jk) = dmspp(ji,jj,jk)+rphdmd(ji,jj,jk,jl)*tr(ji,jj,jk,jl,Kbb)
        END DO
# endif
      END DO
      END DO
      END DO
!!
!! ------------------------------------------------------------
!! Zooplankton mortality
!! ------------------------------------------------------------
!!
      IF (nn_morsqu == 1) THEN
!
! Squared mortality to make model more stable / limit competitive exclusion
! -------------------------------------------------------------------------
        DO jk = 1, jpkm1
        DO jj = ntsj, ntej
        DO ji = ntsi, ntei
!
! jpgel=jpcru-1 unless forams are used instead of GEL
          DO jl = jpcru-1, jpcru
            cmpfoo(jl) = max((tr(ji,jj,jk,jl,Kbb)-rn_gramin),0._wp)
          END DO
!
! crustacean macrozooplankton predation mortality turns to near zero under full ice cover,
! this is a protection mechanisms specific to krill
          torcru(ji,jj,jk) = rn_morcru/rjjss*rfact*cmpfoo(jpcru)**2                         &
      &     *tmask(ji,jj,jk)*(rn_motcru**tsnbio(ji,jj,jk,1))*max(1-fr_i(ji,jj),0.01_wp)
# if ! defined key_trc_foram
          torgel(ji,jj,jk) = rn_morgel/rjjss*rfact*cmpfoo(jpgel)**2                         &
      &     *tmask(ji,jj,jk)*(rn_motgel**tsnbio(ji,jj,jk,1))
# endif
        END DO
        END DO
        END DO
      ELSE
!
! Mortality of crustaceans using total biomass as a proxy for top predators
! -------------------------------------------------------------------------
!
        DO jk = 1, jpkm1
        DO jj = ntsj, ntej
        DO ji = ntsi, ntei
!
! jpgel = jpcru-1 unless foraminifers (FOR) are used instead of gelatinous (GEL)
          DO jl = jpcru-1, jpcru
            cmpfoo(jl) = max((tr(ji,jj,jk,jl,Kbb)-rn_gramin),0._wp)
          END DO
!
! sum all the phytoplankton + zooplankton biomass
          compabio = 0
          DO jl = jppro, jpdia+jppft-1
            compabio = compabio + tr(ji,jj,jk,jl,Kbb)
          END DO
!
! crustacean macrozooplankton predation mortality turns to near zero when ice is present
! this is a protection mechanism specific to krill
          torcru(ji,jj,jk) = rn_morcru/rjjss*rfact*cmpfoo(jpcru)                &
      &     /(rn_mokcru+cmpfoo(jpcru))*compabio                                 &
      &     *tmask(ji,jj,jk)*(rn_motcru**tsnbio(ji,jj,jk,1))                    &
      &     *max((1-fr_i(ji,jj)/(fr_i(ji,jj)+rtrn)),0.01_wp)
!
! add mortality by top predators on gelatinous zooplankton, using global biomass as a proxy
# if ! defined key_trc_foram
          torgel(ji,jj,jk) =                                                            &
!     &     rn_morgel/rjjss*rfact*cmpfoo(jpgel)*morfsh(ji,jj)                           &
! changing proxy biomass mortality to fish mortality ^^
      &     rn_morgel/rjjss*rfact*cmpfoo(jpgel)/(rn_mokgel+cmpfoo(jpgel))*compabio      &
      &       *tmask(ji,jj,jk)*(rn_motgel**tsnbio(ji,jj,jk,1))
# endif
        END DO
        END DO
        END DO
      END IF
!
!
   !!======================================================================
END SUBROUTINE compute_loss_terms
end module bgclos
