module bgcbio
  use oce_trc, only: wp

  implicit none(type, external)

  private

  public calculate_ecosystem

  contains
  subroutine calculate_ecosystem(kt, Kbb, Kmm, Krhs)

    ! begin-doc
    !!======================================================================
    !!                       ***  ROUTINE bgcbio  ***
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
    !!   'key_trc_n2o'    :  calculates N2O fluxes
    !!   'key_trc_dms'    :  includes the DMS cycles and fluxes
    !!   'key_trc_foram'  :  includes zooplankton calcifiers (foram)
    !!   'key_trc_piic'   :  addtional tracer with pre-industrical DIC
    !!   'key_trc_ch4'    :  calculates CH4 fluxes
    !!
    !!----------------------------------------------------------------------
    !!
    !!   Purpose     :  computes all ecosystem sources and sinks
    !!
    !!   Action      :  1) calls subroutines
    !!                     bgcqsr  :  compute temperature trend due to solar radiation
    !!                     bgcpro  :  compute the phytoplankton production
    !!                     bgclos  :  calculate loss terms
    !!                     bgcsnk  :  compute vertical flux (sink) of particular matter
    !!                     bgcnul  :  set processes to zero to protect tracers going negative
    !!
    !!                  2) revises growth and loss variables after nul test
    !!
    !!                  3) adds ecosystem sources and sinks to tracers
    !!
    !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
    !!                  https://zenodo.org/records/17909807
    !!
    !!                  Buitenhuis et al. 2019 doi:10.1029/2018GB006110
    !!
    !!                  Le Quere et al., Biogeosciences (2016)
    !!
    !!----------------------------------------------------------------------
    ! end-doc

    ! parameters and commons
    use trp_trc, only: tr, rtrn        !  passive tracers
    use par_planktom, only: jpara, jpbac, jpbfe, jpbsi, jpcal, jpcoc, jpcru, jpdia, jpdin, jpdoc
    use par_planktom, only: jpfix, jpfer, jpgel, jpgon, jpgoc, jphoc, jpoxy, jppo4, jppte, jppoc
    use par_planktom, only: jpsfe, jpsil, jptal, jpufe, jppft, jpzft, jpdic, jpdsi
    use sms_planktom, only: grazoo, grazoc, grazof, grizoo, grafer, grarem, grapoc
    use sms_planktom, only: resbac, resphy, reszoo, trophic, grazing, docphy, denitr, delo2
    use sms_planktom, only: jpfoo, proara, prcaca, prophy, prorca3, bactge, prodt
    use sms_planktom, only: losbsi, losara, loscal
    use sms_planktom, only: remsfe, rembfe, remufe, remdoc, rempoc, remgoc, remhoc, remdsi, remgon,&
    & rbafer, xscave
    use sms_planktom, only: alknut, ferat3, minfer, ngochoc, nn_gonmin, nn_gonmax, nn_sizzoo, ubafer
    use sms_planktom, only: snkpoc, snkgoc, snkhoc, snkara, snkcal, snkdsi, snkgon, snksfe, snkbfe,&
    & snkufe
    use sms_planktom, only: torcru, torgel
    use sms_planktom, only: dust, irondep, sidep, deppo4, depdoc, deppoc, depfer, depsil, depdic, &
    & depnit, atmdin, dinpft, stofoo, mgezoo
    use sms_planktom, only: xagg, xaggdoc, xaggdoc2, xaggfe
    use sms_planktom, only: ppint, ppt, pptdoc
    use sms_planktom, only: ratc2n, rato2c, ratn2c
    use sms_planktom, only: rfact, rfactr
    use sms_planktom, only: tchl, out2d, out3d
    use sms_planktom, only: rn_fersol, rn_silsol, rn_unazoo, rn_ggezoo, rn_sigzoo,&
    & rn_forcal, rn_coccal, rn_pteara, rn_disfor, rn_disara, rn_discal, rn_fersol, rn_fersol
# if defined key_trc_dms
    use sms_planktom, only: rn_assdms, rn_rdddms, rn_xpldmd, rn_etomax
# endif
# if defined key_trc_ch4
    use sms_planktom, only: rn_proch1, rn_proch2, rn_proch3, rn_proch4, rn_botch1, rn_botch2, &
    & rn_botch3
# endif
# if defined key_trc_n2o
    use sms_planktom, only: rn_aoun2s, rn_betn2s, rn_decn2s, rn_omxn2s, nn_deun2s
# endif
    use oce, only: ts   ! 4D T-S fields
    use dom_oce, only: gdept_1d, tmask, mbkt, e3t_3d, e3t_1d
    use dom_oce, only: gphit, glamt   ! latitude and longitude, for Python coupling
    use par_oce, only: jpkm1, ntej, ntei, ntsi, ntsj
    use par_oce, only: jp_tem, jp_sal
    !use oce_trc         !  ocean variables
    !use lbclnk          !  ocean lateral boundary conditions
    use lib_mpp, ONLY : ctl_warn
    use output, only: is_output, output_variable
    use in_out_manager, only: lwp, numout
    !use traqsr          !  light penetration
    use bgcqsr, only: compute_solar_radiation
    use bgcpro, only: compute_production
    use bgclos, only: compute_loss_terms
    use bgcnul, only: prevent_negativity
    use bgcsnk, only: compute_vertical_sinking
    use pycpl, only: send_to_python   ! Python coupling module

    ! local variables
    integer, intent(in)  :: kt, Kbb, Kmm, Krhs
    integer  :: ikt, ji, jj, jk, jl, jm, jn, level
    integer  :: jm_max, jn_min
    real(wp) :: consum, consump, gongoc, dgongoc, mfecal, dumch4, temch4
    real(wp) :: omeara, omecal, remara, remco3
    real(wp) :: zgrdmp
    real(wp) :: zgochoc(2)

# if defined key_trc_n2o
    real(wp) :: dumn2s, lo2n2s
# endif

#  include "domzgr_substitute.h90"

    !!---------------------------------------------------------------------
    !! Initialisation of variables
    !!---------------------------------------------------------------------

    grazing = 0.
    ppint   = 0.
    ppt     = 0.
    pptdoc  = 0.
    tchl    = 0.
    trophic = 0.
    out2d   = 0.
    out3d   = 0.
    zgochoc = 0.

    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei

          ! Iron and Si deposition at the surface
          ! ---------------------------------------------------------------------
          !
          !    - The dust variable is in kgdust/m2/s (from Jickells et al. 2005)
          !    - We use 0.035gFe/gdust, 0.308 gSi/gdust (or 8.8 gSi/gFe)
          !    - The solubility of Fe in dust is rn_fersol (usually 2%. set in namelist)
          !    - The solubility of Si in dust is 7.5%
          !    - Variables irondep and sidep and in mol/L/time_step for Fe and Si, respectively
          !    - kg/m3 = g/L
          !    - The molecular weight of Fe and Si is 55.85 and 28.01, respectively
          !    - 0.3314 is the correction so that the total iron added is the same as when iron was
          !      only added at the surface (0.80037 kmol/s), and is approximately the integral of
          !         (gdept_1d(jk)/gdept_1d(1))**(-0.858) over 30 layers
          !
          ! ---------------------------------------------------------------------

          irondep(ji,jj,jk) = dust(ji,jj) * rn_fersol * rfact &
          & * (gdept_1d(jk)/gdept_1d(1))**(-0.858_wp) &
          & * 0.3314_wp/(e3t_0(ji,jj,jk) * 55.85_wp)
          sidep(ji,jj,jk) = irondep(ji,jj,jk)*(0.308_wp/0.035_wp)&
          & *(rn_silsol/rn_fersol)*(55.85_wp/28.01_wp)
        end do
      end do
    end do

    if (lwp) call flush(numout)

    !! ---------------------------------------------------------------------
    !! Call biological production and loss terms
    !! ---------------------------------------------------------------------
    !!
    ! Compute temperature trend due to solar radiation penetration
    ! ------------------------------------------------------------

    IF (lwp) WRITE(numout,*) "      call bgcqsr : compute temperature trend due to solar radiation"
    CALL compute_solar_radiation(kt, Kbb, ts, Krhs)
    IF (lwp) CALL FLUSH(numout)

    ! Call optical/production routine to compute phytoplankton growth rate over the global ocean
    ! Growth rates for each element are computed (C, Si, Fe, Chl)
    ! ------------------------------------------------------------------------------------------

    IF (lwp) WRITE(numout,*) "      call bgcpro : compute phytoplankton growth rate"
    CALL compute_production(kt, Kbb)
    IF (lwp) CALL FLUSH(numout)

    ! Calculate loss rates
    ! --------------------

    IF (lwp) WRITE(numout,*) "      call bgclos : calculate loss rates"
    CALL compute_loss_terms(Kbb)
    IF (lwp) CALL FLUSH(numout)

    ! Call subroutine for computation of the vertical flux of particulate organic matter
    ! ----------------------------------------------------------------------------------

    IF (lwp) WRITE(numout,*) "      call bgcsnk : compute vertical sinking"
    CALL compute_vertical_sinking(Kbb, Krhs)
    IF (lwp) CALL FLUSH(numout)

    ! Pre-compute concentration changes of the (rapidly varying) tracers to prevent them falling
    ! below 0
    ! ------------------------------------------------------------------------------------------

    IF (lwp) WRITE(numout,*) "      call bgcnul : prevent passive tracers from going negative"
    CALL prevent_negativity(Kbb)
    IF (lwp) CALL FLUSH(numout)

    !! --------------------------------------------------------------------
    !! Recompute the sources and sinks (SMS) related to zooplankton grazing
    !! --------------------------------------------------------------------

    grazoc = 0.
    grazof = 0.

    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei

          ! assign grazing to organic matter. For each food source, sum the ingestion of each
          ! zooplankton variable grazoc is for carbon, grazof is for iron
          do jn = 1, jpfoo
            jm = grizoo(1,jn)
            jl = grizoo(2,jn)
            grazoc(ji,jj,jk,jm) = grazoc(ji,jj,jk,jm)+grazoo(ji,jj,jk,jm,jl)
            grazof(ji,jj,jk,jm) = grazof(ji,jj,jk,jm)+grazoo(ji,jj,jk,jm,jl)*stofoo(ji,jj,jk,jl,2)

            ! calculate the level (1 = detrititus, 2 = carnivory, 3 = herbivory)
            level = min(max(int(float(jl-jpbac)/float(jpzft)+0.81_wp),0),2)+1
            trophic(ji,jj,jk,level) = trophic(ji,jj,jk,level)+grazoo(ji,jj,jk,jm,jl)
          end do

          ! calculate GGE (gross gross efficiency, mgezoo) for each zooplankton
          ! calculate remineralisation; grarem is for carbon, grafer is for iron
          ! calculate fecal pellet production to sinking material grapoc
          do jm = 1, jpzft
            mgezoo(ji,jj,jk,jm) = min(1._wp-rn_unazoo(jm),rn_ggezoo(jm)          &
            &     +reszoo(ji,jj,jk,jm)/max(rtrn,grazoc(ji,jj,jk,jm)),             &
            &     grazof(ji,jj,jk,jm)*(1._wp-rn_unazoo(jm))                          &
            &     /max(grazoc(ji,jj,jk,jm)*ferat3,minfer))
            grafer(ji,jj,jk,jm) = grazof(ji,jj,jk,jm)*(1._wp-rn_unazoo(jm))      &
            &     -ferat3*mgezoo(ji,jj,jk,jm)*grazoc(ji,jj,jk,jm)
            grarem(ji,jj,jk,jm) = grazoc(ji,jj,jk,jm)*(1._wp-mgezoo(ji,jj,jk,jm)-rn_unazoo(jm))
            grapoc(ji,jj,jk,jm) = grazoc(ji,jj,jk,jm)*rn_unazoo(jm)
          end do

          ! calculate the bacterial growth efficiency
          bactge(ji,jj,jk) = min(bactge(ji,jj,jk),                            &
          &   (ubafer(ji,jj,jk)+remsfe(ji,jj,jk)+rembfe(ji,jj,jk)               &
          &   +remufe(ji,jj,jk))/max((remdoc(ji,jj,jk)+rempoc(ji,jj,jk)         &
          &   +remgoc(ji,jj,jk)+remhoc(ji,jj,jk))*ferat3,minfer))

# if defined key_trc_dms
          ! recalculate prodms and prodmd
          do jl = jpdia, jpdia+jppft-1
            zgrdmp = 0.
            do jm = 1, jpzft
              zgrdmp = zgrdmp+grazoo(ji,jj,jk,jm,jl)*(1._wp-mgezoo(ji,jj,jk,jm)-rn_assdms(jm)    &
              & * rn_unazoo(jm))
            end do

            prodmd(ji,jj,jk) = prodmd(ji,jj,jk)+((1._wp-rn_rdddms)* zgrdmp)*rphdmd(ji,jj,jk,jl)
            prodms(ji,jj,jk) = prodms(ji,jj,jk)+(rn_rdddms*zgrdmp+            &
            &     rn_xpldmd(jl)*rfact/rjjss*etot(ji,jj,jk)/rn_etomax*             &
            &     tr(ji,jj,jk,jl,Kbb))*rphdmd(ji,jj,jk,jl)
          end do
# endif

          !! -------------------------------------------------------
          !! Determination of tracer concentrations as a function of biological sources and sinks
          !! -------------------------------------------------------
          !!
          ! calculate the sum of all the PFT respiration terms (bacteria, phytoplankton,
          ! zooplankton)
          consum = (1._wp-bactge(ji,jj,jk))*(remdoc(ji,jj,jk)                    &
          &   +rempoc(ji,jj,jk)+remhoc(ji,jj,jk))+resbac(ji,jj,jk)/3.0_wp
          do jl = jpdia, jpdia+jppft-1
            consum = consum +resphy(ji,jj,jk,jl,1)
          end do

          do jm = 1, jpzft
            consum = consum+grarem(ji,jj,jk,jm)*rn_sigzoo(jm)+reszoo(ji,jj,jk,jm)
          end do

          ! calculate the regeneration of PO4 (including all fixed N:C ratio terms)
          consump = consum+remgon(ji,jj,jk)*ratc2n-bactge(ji,jj,jk)*remgoc(ji,jj,jk)

          ! add variable N:C ratio to respiration term
          consum = consum+(1._wp-bactge(ji,jj,jk))*remgoc(ji,jj,jk)
          delo2(ji,jj,jk) = min(rato2c*consum,delo2(ji,jj,jk))

          ! calculate denitrification
          denitr(ji,jj,jk) = 0.8_wp*(rato2c*consum-delo2(ji,jj,jk))

          ! calculate the N2O production
          !        prbn2s = denitr(ji,jj,jk)*rn_denn2o
          !        tr(ji,jj,jk,jpn2o,Krhs) = tr(ji,jj,jk,jpn2o,Krhs)+prbn2s*rfactr
          !        denno3 = max(-0.5,(rn_doxn2o-trno2(ji,jj,jk))/(2.*rn_doxn2o+trno2(ji,jj,jk)))
          !        denno3 = (sin(denno3*rpi)+1.)/2.
          !        degn2o = min(tr(ji,jj,jk,jpn2o,Kbb),0.8*rato2c*consum*denno3*rn_degn2o)
          !        tr(ji,jj,jk,jpn2o,Krhs) = tr(ji,jj,jk,jpn2o,Krhs)-degn2o*rfactr
          !!
          !! ---------------------------------------------------------
          !! Apply the sources and sinks terms to the tracer evolution
          !! ---------------------------------------------------------
          !!
          ! Evolution of O2
          ! ---------------
          !
          ! add to oxygen the consumption by nitrogen fixation, which follows the reaction:
          ! 0.5 N2 + 1.25 O2 + 0.5 H2O -> HNO3
          tr(ji,jj,jk,jpoxy,Krhs) = tr(ji,jj,jk,jpoxy,Krhs)-delo2(ji,jj,jk)*rfactr        &
          &   -(prophy(ji,jj,jk,jpfix,1)+docphy(ji,jj,jk,jpfix))*ratn2c*                    &
          &   (1._wp-dinpft(ji,jj,jk,jpfix))*1.25_wp*rfactr

          prodt(ji,jj,jk) = 0.

          ! Evolution of phytoplankton
          ! --------------------------
          !
          ! loop over phytoplankton types
          do jl = jpdia, jpdia+jppft-1
            tr(ji,jj,jk,jppo4,Krhs) = tr(ji,jj,jk,jppo4,Krhs)-(prophy(ji,jj,jk,jl,1)      &
            &     +docphy(ji,jj,jk,jl))*rfactr
            tr(ji,jj,jk,jpdin,Krhs) = tr(ji,jj,jk,jpdin,Krhs)-(prophy(ji,jj,jk,jl,1)      &
            &     +docphy(ji,jj,jk,jl))*ratn2c*dinpft(ji,jj,jk,jl)*rfactr

            ! calculate productivity (prodt) to add to all phytoplankton
            prodt(ji,jj,jk) = prodt(ji,jj,jk)+prophy(ji,jj,jk,jl,1)+docphy(ji,jj,jk,jl)
            !
            ! create ppint and pptdoc for diagnostics
            ppint(ji,jj) = ppint(ji,jj)+prophy(ji,jj,jk,jl,1)*e3t_0(ji,jj,jk)*1e3_wp*rfactr
            pptdoc(ji,jj,jk) = pptdoc(ji,jj,jk)+docphy(ji,jj,jk,jl)*1e3_wp*rfactr
            !
            ! loop over elements (C, Fe, Chl)
            DO jm = 0, 2
              tr(ji,jj,jk,jl+jm*jppft,Krhs) = tr(ji,jj,jk,jl+jm*jppft,Krhs)               &
              &       +(prophy(ji,jj,jk,jl,jm+1)-resphy(ji,jj,jk,jl,jm+1))*rfactr
              DO jn = 1, jpzft
                tr(ji,jj,jk,jl+jm*jppft,Krhs) = tr(ji,jj,jk,jl+jm*jppft,Krhs)             &
                &         -grazoo(ji,jj,jk,jn,jl)*stofoo(ji,jj,jk,jl,jm+1)*rfactr
              END DO
            END DO
            !
            tr(ji,jj,jk,jpdoc,Krhs) = tr(ji,jj,jk,jpdoc,Krhs)+docphy(ji,jj,jk,jl)*rfactr
            tr(ji,jj,jk,jpoxy,Krhs) = tr(ji,jj,jk,jpoxy,Krhs)+rato2c*(prophy(ji,jj,jk,jl,1)       &
            &     +docphy(ji,jj,jk,jl))*rfactr
            tr(ji,jj,jk,jpfer,Krhs) = tr(ji,jj,jk,jpfer,Krhs)                                     &
            &     +(resphy(ji,jj,jk,jl,2)-prophy(ji,jj,jk,jl,2))*rfactr
          END DO
          !
          ! Evolution of Calcite
          ! --------------------
          !
          ! production of attached CaCO3 (no tracer, but subtracted from DIC and ALK)
          ! cal is for calcite, ara is for aragonite
# if defined key_trc_foram
          prcaca(ji,jj,jk) =                                          &
          &   rn_forcal*mgezoo(ji,jj,jk,2)*grazoc(ji,jj,jk,2)+          &
          &   rn_coccal*prophy(ji,jj,jk,jpcoc,1)
# else
          prcaca(ji,jj,jk) =                                          &
          &   rn_coccal*prophy(ji,jj,jk,jpcoc,1)
# endif

# if defined key_trc_foram
          proara(ji,jj,jk) = rn_pteara*mgezoo(ji,jj,jk,3)*grazoc(ji,jj,jk,3)
          !
          ! transfer of attached CaCO3 to sinking CaCO3 by loss processes
          losara(ji,jj,jk) = rn_pteara*reszoo(ji,jj,jk,3)
          losfor(ji,jj,jk) = rn_forcal*reszoo(ji,jj,jk,2)
          DO jm = 3, jpzft
            losfor(ji,jj,jk) = losfor(ji,jj,jk)+rn_forcal*grazoo(ji,jj,jk,jm,jpfor)
          END DO
          tr(ji,jj,jk,jpcal,Krhs) = tr(ji,jj,jk,jpcal,Krhs)+(1_wp-rn_disfor)*losfor(ji,jj,jk)*rfactr
          DO jm = 4, jpzft
            losara(ji,jj,jk) = losara(ji,jj,jk)+rn_pteara*grazoo(ji,jj,jk,jm,jppte)
          END DO
# else
          proara(ji,jj,jk) = rn_pteara*mgezoo(ji,jj,jk,2)*grazoc(ji,jj,jk,2)
          !
          ! transfer of attached CaCO3 to sinking CaCO3 by loss processes
          losara(ji,jj,jk) = rn_pteara*reszoo(ji,jj,jk,2)
          DO jm = 3, jpzft
            losara(ji,jj,jk) = losara(ji,jj,jk)+rn_pteara*grazoo(ji,jj,jk,jm,jppte)
          END DO
# endif
          tr(ji,jj,jk,jpara,Krhs) = tr(ji,jj,jk,jpara,Krhs)+((1._wp-rn_disara)*losara(ji,jj,jk)   &
          &   +(snkara(ji,jj,jk)-snkara(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
# if defined key_trc_foram
          tr(ji,jj,jk,jpdic,Krhs) = tr(ji,jj,jk,jpdic,Krhs)-proara(ji,jj,jk)*rfactr               &
          &   +rn_disfor*losfor(ji,jj,jk)*rfactr                                                  &
          &   +rn_disara*losara(ji,jj,jk)*rfactr
# else
          tr(ji,jj,jk,jpdic,Krhs) = tr(ji,jj,jk,jpdic,Krhs)-proara(ji,jj,jk)*rfactr               &
          &   +rn_disara*losara(ji,jj,jk)*rfactr
# endif
# if defined key_trc_piic
#  if defined key_trc_foram
          tr(ji,jj,jk,jppiic,Krhs) = tr(ji,jj,jk,jppiic,Krhs)-proara(ji,jj,jk)*rfactr             &
          &   +rn_disfor*losfor(ji,jj,jk)*rfactr                                                  &
          &   +rn_disara*losara(ji,jj,jk)*rfactr
# else
          tr(ji,jj,jk,jppiic,Krhs) = tr(ji,jj,jk,jppiic,Krhs)-proara(ji,jj,jk)*rfactr             &
          &   +rn_disara*losara(ji,jj,jk)*rfactr
#  endif
# endif
# if defined key_trc_foram
          tr(ji,jj,jk,jptal,Krhs) = tr(ji,jj,jk,jptal,Krhs)-2._wp*proara(ji,jj,jk)*rfactr         &
          &   +2._wp*rn_disfor*losfor(ji,jj,jk)*rfactr                                            &
          &   +2._wp*rn_disara*losara(ji,jj,jk)*rfactr
# else
          tr(ji,jj,jk,jptal,Krhs) = tr(ji,jj,jk,jptal,Krhs)-2._wp*proara(ji,jj,jk)*rfactr         &
          &   +2._wp*rn_disara*losara(ji,jj,jk)*rfactr
# endif

          ! transfer of attached CaCO3 to sinking CaCO3 by loss processes
          loscal(ji,jj,jk) = rn_coccal*resphy(ji,jj,jk,jpcoc,1)
          DO jm = 1, jpzft
            loscal(ji,jj,jk) = loscal(ji,jj,jk)+rn_coccal*grazoo(ji,jj,jk,jm,jpcoc)
          END DO

          tr(ji,jj,jk,jpcal,Krhs) = tr(ji,jj,jk,jpcal,Krhs)+((1._wp-rn_discal)*loscal(ji,jj,jk)   &
          &   +(snkcal(ji,jj,jk)-snkcal(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of PO4
          ! ----------------
          !
          tr(ji,jj,jk,jppo4,Krhs) = tr(ji,jj,jk,jppo4,Krhs)+(consump+deppo4(ji,jj,jk))*rfactr
          tr(ji,jj,jk,jpdin,Krhs) = tr(ji,jj,jk,jpdin,Krhs)+(consump*ratn2c+depnit(ji,jj,jk)      &
          &   +atmdin(ji,jj,jk)-denitr(ji,jj,jk))*rfactr
          prodt(ji,jj,jk) = prodt(ji,jj,jk)-consum
          !
          ! Evolution of zooplankton
          ! ------------------------
          !
          DO jm = 1, jpzft
            tr(ji,jj,jk,jpbac+jm,Krhs) = tr(ji,jj,jk,jpbac+jm,Krhs)+(mgezoo(ji,jj,jk,jm)          &
            &   *grazoc(ji,jj,jk,jm)-reszoo(ji,jj,jk,jm))*rfactr
          END DO
# if defined key_trc_foram
          jm_max = jpzft-1
# else
          jm_max = jpzft
# endif
          do jm = 0, jm_max
# if defined key_trc_foram
            jn_min = jm+1
# else
            jn_min = 1
# endif
            do jn = jn_min, jpzft
              tr(ji,jj,jk,jpbac+jm,Krhs) = tr(ji,jj,jk,jpbac+jm,Krhs)                             &
              &       -grazoo(ji,jj,jk,jn,jpbac+jm)*rfactr
            END DO
          END DO
          !
          ! Evolution of Macrozooplankton (crustaceans and jellyfish)
          ! ---------------------------------------------------------
          !
          tr(ji,jj,jk,jpcru,Krhs) = tr(ji,jj,jk,jpcru,Krhs)-torcru(ji,jj,jk)*rfactr
# if ! defined key_trc_foram
          tr(ji,jj,jk,jpgel,Krhs) = tr(ji,jj,jk,jpgel,Krhs)-torgel(ji,jj,jk)*rfactr
# endif

          ! Evolution of Bacteria
          ! ---------------------
          !
          tr(ji,jj,jk,jpbac,Krhs) = tr(ji,jj,jk,jpbac,Krhs)+(bactge(ji,jj,jk)*            &
          &   (remdoc(ji,jj,jk)+rempoc(ji,jj,jk)+remgoc(ji,jj,jk)                           &
          &   +remhoc(ji,jj,jk))-resbac(ji,jj,jk))*rfactr
          !
          ! Evolution of DOC and particles
          ! ------------------------------
          !
          tr(ji,jj,jk,jpdoc,Krhs) = tr(ji,jj,jk,jpdoc,Krhs)-remdoc(ji,jj,jk)*rfactr               &
          &+(resbac(ji,jj,jk)/3.0_wp-xaggdoc(ji,jj,jk)-xaggdoc2(ji,jj,jk)+depdoc(ji,jj,jk))*rfactr
          gongoc = tr(ji,jj,jk,jpgon,Kbb)/max(tr(ji,jj,jk,jpgoc,Kbb),rtrn)
          !
          DO jm = 1, jpzft
            tr(ji,jj,jk,jpdoc,Krhs) = tr(ji,jj,jk,jpdoc,Krhs)                                     &
            &     +grarem(ji,jj,jk,jm)*(1._wp-rn_sigzoo(jm))*rfactr
            tr(ji,jj,jk,jppoc,Krhs) = tr(ji,jj,jk,jppoc,Krhs)-grazoo(ji,jj,jk,jm,jppoc)*rfactr
            tr(ji,jj,jk,jpgoc,Krhs) = tr(ji,jj,jk,jpgoc,Krhs)-grazoo(ji,jj,jk,jm,jpgoc)*rfactr
            tr(ji,jj,jk,jpgon,Krhs) = tr(ji,jj,jk,jpgon,Krhs) &
                                  & - grazoo(ji,jj,jk,jm,jpgoc)*gongoc*rfactr
            tr(ji,jj,jk,jphoc,Krhs) = tr(ji,jj,jk,jphoc,Krhs)-grazoo(ji,jj,jk,jm,jphoc)*rfactr

            !
            tr(ji,jj,jk,jppoc+nn_sizzoo(jm),Krhs) = tr(ji,jj,jk,jppoc+nn_sizzoo(jm),Krhs)         &
            &     +grapoc(ji,jj,jk,jm)*rfactr
            tr(ji,jj,jk,jpfer,Krhs) = tr(ji,jj,jk,jpfer,Krhs)+(grafer(ji,jj,jk,jm)                &
            &     +ferat3*reszoo(ji,jj,jk,jm))*rfactr
            tr(ji,jj,jk,jpsfe,Krhs) = tr(ji,jj,jk,jpsfe,Krhs)-grazoo(ji,jj,jk,jm,jppoc)           &
            &     *stofoo(ji,jj,jk,jppoc,2)*rfactr
            tr(ji,jj,jk,jpbfe,Krhs) = tr(ji,jj,jk,jpbfe,Krhs)-grazoo(ji,jj,jk,jm,jpgoc)           &
            &     *stofoo(ji,jj,jk,jpgoc,2)*rfactr
            tr(ji,jj,jk,jpufe,Krhs) = tr(ji,jj,jk,jpufe,Krhs)-grazoo(ji,jj,jk,jm,jphoc)           &
            &     *stofoo(ji,jj,jk,jphoc,2)*rfactr
            tr(ji,jj,jk,jpsfe+nn_sizzoo(jm),Krhs) = tr(ji,jj,jk,jpsfe+nn_sizzoo(jm),Krhs)         &
            &     +rn_unazoo(jm)*grazof(ji,jj,jk,jm)*rfactr
          END DO
# if ! defined key_trc_foram
          zgochoc(ngochoc) = torgel(ji,jj,jk) + torcru(ji,jj,jk)
# else
          zgochoc(ngochoc) = torcru(ji,jj,jk)
# endif
          !
          ! Evolution of nitrogen in large particles
          ! ----------------------------------------
          !
          dgongoc=gongoc-ratn2c
          DO jm = nn_gonmin, nn_gonmax
            tr(ji,jj,jk,jpgon,Krhs) = tr(ji,jj,jk,jpgon,Krhs) &
                                  & + float(nn_sizzoo(jm))*(grapoc(ji,jj,jk,jm)*ratn2c &
                                  & + grazoo(ji,jj,jk,jm,jpgoc)*rn_unazoo(jm)*dgongoc)*rfactr
          END DO
          !
          ! Evolution of small POC
          ! ----------------------
          !
          tr(ji,jj,jk,jppoc,Krhs) = tr(ji,jj,jk,jppoc,Krhs)+(resbac(ji,jj,jk)/3.0_wp              &
          &   -rempoc(ji,jj,jk)+(snkpoc(ji,jj,jk)-snkpoc(ji,jj,jk+1))/e3t_0(ji,jj,jk)             &
          &   -xagg(ji,jj,jk)+xaggdoc(ji,jj,jk)+deppoc(ji,jj,jk))*rfactr
          !
          ! Evolution of big POC
          ! --------------------
          !
          zgrdmp = zgochoc(1)+xagg(ji,jj,jk)+xaggdoc2(ji,jj,jk)
          tr(ji,jj,jk,jpgoc,Krhs) = tr(ji,jj,jk,jpgoc,Krhs)+(zgrdmp-remgoc(ji,jj,jk)              &
          &   +(snkgoc(ji,jj,jk)-snkgoc(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          tr(ji,jj,jk,jpgon,Krhs) = tr(ji,jj,jk,jpgon,Krhs)+(zgrdmp*ratn2c-remgon(ji,jj,jk)       &
          &   +(snkgon(ji,jj,jk)-snkgon(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of huge POC
          ! --------------------
          !
          tr(ji,jj,jk,jphoc,Krhs) = tr(ji,jj,jk,jphoc,Krhs)+(zgochoc(2)-remhoc(ji,jj,jk)          &
          &   +(snkhoc(ji,jj,jk)-snkhoc(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of dissolved Iron
          ! ---------------------------
          !
          tr(ji,jj,jk,jpfer,Krhs) = tr(ji,jj,jk,jpfer,Krhs)+(rbafer(ji,jj,jk)-ubafer(ji,jj,jk)    &
          &   -xscave(ji,jj,jk)+irondep(ji,jj,jk)+depfer(ji,jj,jk))*rfactr
          !
          ! Evolution of small biogenic Iron
          ! --------------------------------
          !
          tr(ji,jj,jk,jpsfe,Krhs) = tr(ji,jj,jk,jpsfe,Krhs)+(deppoc(ji,jj,jk)*ferat3              &
          &   -remsfe(ji,jj,jk)-xaggfe(ji,jj,jk)                                                  &
          &   +(snksfe(ji,jj,jk)-snksfe(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of big biogenic Iron
          ! ------------------------------
          !
          tr(ji,jj,jk,jpbfe,Krhs) = tr(ji,jj,jk,jpbfe,Krhs)+(ferat3*zgochoc(1)+xaggfe(ji,jj,jk)   &
          &   -rembfe(ji,jj,jk)+(snkbfe(ji,jj,jk)-snkbfe(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of huge biogenic Iron
          ! ------------------------------
          !
          tr(ji,jj,jk,jpufe,Krhs) = tr(ji,jj,jk,jpufe,Krhs)+(ferat3*zgochoc(2)-remufe(ji,jj,jk)   &
          &   +(snkufe(ji,jj,jk)-snkufe(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of biogenic Silica
          ! ----------------------------
          !
          tr(ji,jj,jk,jpbsi,Krhs) = tr(ji,jj,jk,jpbsi,Krhs)+(prorca3(ji,jj,jk)                    &
          &   -losbsi(ji,jj,jk))*rfactr
          !
          ! Evolution of sinking biogenic silica
          ! ------------------------------------
          !
          tr(ji,jj,jk,jpdsi,Krhs) = tr(ji,jj,jk,jpdsi,Krhs)+(losbsi(ji,jj,jk)-remdsi(ji,jj,jk)    &
          &   +(snkdsi(ji,jj,jk)-snkdsi(ji,jj,jk+1))/e3t_0(ji,jj,jk))*rfactr
          !
          ! Evolution of dissolved Silica
          ! -----------------------------
          !
          tr(ji,jj,jk,jpsil,Krhs) = tr(ji,jj,jk,jpsil,Krhs)+(remdsi(ji,jj,jk)-prorca3(ji,jj,jk)   &
          &   +depsil(ji,jj,jk)+sidep(ji,jj,jk))*rfactr
# if defined key_trc_dms
          !!
          !! Evolution of DMS,DMD
          !! --------------------
          !!
          tr(ji,jj,jk,jpdmd,Krhs) = tr(ji,jj,jk,jpdmd,Krhs)+(prodmd(ji,jj,jk)                     &
          &   -degdmd(ji,jj,jk))*rfactr
          tr(ji,jj,jk,jpdms,Krhs) = tr(ji,jj,jk,jpdms,Krhs)+(prodms(ji,jj,jk)                     &
          &   +0.5_wp*dmddms(ji,jj,jk)-degdms(ji,jj,jk))*rfactr
# endif
          !
          ! Consumption of Total (12C)O2
          ! ----------------------------
          !
          tr(ji,jj,jk,jpdic,Krhs) = tr(ji,jj,jk,jpdic,Krhs)+(depdic(ji,jj,jk)-prodt(ji,jj,jk)     &
          &   -prcaca(ji,jj,jk)+rn_discal*loscal(ji,jj,jk))*rfactr
          !
# if defined key_trc_piic
          tr(ji,jj,jk,jppiic,Krhs) = tr(ji,jj,jk,jppiic,Krhs)+(depdic(ji,jj,jk)-prodt(ji,jj,jk)   &
          &   -prcaca(ji,jj,jk)+rn_discal*loscal(ji,jj,jk))*rfactr
# endif
          !
          ! Consumption of alkalinity due to ca++ uptake and increase of alkalinity due to nitrate
          ! consumption during organic soft tissue production
          ! --------------------------------------------------------------------------------------
          !
          tr(ji,jj,jk,jptal,Krhs) = tr(ji,jj,jk,jptal,Krhs)+(alknut*prodt(ji,jj,jk)               &
          &   -2._wp*prcaca(ji,jj,jk)+2._wp*rn_discal*loscal(ji,jj,jk)                            &
          &   +depdic(ji,jj,jk)+denitr(ji,jj,jk))*rfactr
          !       deln2o = nitrif*rn_aoun2o
          !       tr(ji,jj,jk,jpn2o,Krhs)= tr(ji,jj,jk,jpn2o,Krhs)+deln2o*rfactr
        END DO
      END DO
    END DO
    IF (lwp) CALL FLUSH(numout)
    !!
    !! --------------------------------------------------------------------
    !! Apply the biological sources and sinks to the other greenhouse gases
    !! --------------------------------------------------------------------
    !!
    ! CH4 model
    ! ---------
    !
# if defined key_trc_ch4
    do jj = ntsj, ntej
      do ji = ntsi, ntei
        ikt = max(mbkt(ji,jj)-1,1)

        IF (ikt <= 24) THEN
          DO jk = 1, 24
            STOP "implement CH4 in TOM12"
            !tr(ji,jj,jk,jpch1,Krhs)  = tr(ji,jj,jk,jpch1,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch2,Krhs)  = tr(ji,jj,jk,jpch2,Krhs)+mfecal*rn_proch2*rfactr
            !tr(ji,jj,jk,jpch3,Krhs)  = tr(ji,jj,jk,jpch3,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr
            !tr(ji,jj,jk,jpch4,Krhs)  = tr(ji,jj,jk,jpch4,Krhs)+mfecal*rn_proch3*rfactr
            !tr(ji,jj,jk,jpch5,Krhs)  = tr(ji,jj,jk,jpch5,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch6,Krhs)  = tr(ji,jj,jk,jpch6,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr
            !tr(ji,jj,jk,jpch7,Krhs)  = tr(ji,jj,jk,jpch7,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch8,Krhs)  = tr(ji,jj,jk,jpch8,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr
            !tr(ji,jj,jk,jpch9,Krhs)  = tr(ji,jj,jk,jpch9,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch10,Krhs) = tr(ji,jj,jk,jpch10,Krhs)+mfecal*rn_proch2*rfactr
            !tr(ji,jj,jk,jpch11,Krhs) = tr(ji,jj,jk,jpch11,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr
            !tr(ji,jj,jk,jpch12,Krhs) = tr(ji,jj,jk,jpch12,Krhs)+mfecal*rn_proch3*rfactr
            !tr(ji,jj,jk,jpch13,Krhs) = tr(ji,jj,jk,jpch13,Krhs)+mfecal*rn_proch4*rfactr
            !tr(ji,jj,jk,jpch14,Krhs) = tr(ji,jj,jk,jpch14,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch15,Krhs) = tr(ji,jj,jk,jpch15,Krhs)+mfecal*rn_proch2*rfactr
            !tr(ji,jj,jk,jpch16,Krhs) = tr(ji,jj,jk,jpch16,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr
            !tr(ji,jj,jk,jpch17,Krhs) = tr(ji,jj,jk,jpch17,Krhs)+mfecal*rn_proch2*0.75_wp*rfactr
            !tr(ji,jj,jk,jpch18,Krhs) = tr(ji,jj,jk,jpch18,Krhs)+mfecal*rn_proch2*1.25_wp*rfactr
            !tr(ji,jj,jk,jpch19,Krhs) = tr(ji,jj,jk,jpch19,Krhs)+mfecal*rn_proch2*rfactr
            !tr(ji,jj,jk,jpch20,Krhs) = tr(ji,jj,jk,jpch20,Krhs)+mfecal*rn_proch2*rfactr
            !tr(ji,jj,jk,jpch21,Krhs) = tr(ji,jj,jk,jpch21,Krhs)+mfecal*rn_proch2*1.25_wp*rfactr
            !tr(ji,jj,jk,jpch22,Krhs) = tr(ji,jj,jk,jpch22,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch23,Krhs) = tr(ji,jj,jk,jpch23,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr
            !tr(ji,jj,jk,jpch24,Krhs) = tr(ji,jj,jk,jpch24,Krhs)+mfecal*rn_proch2*0.5_wp*rfactr
            !tr(ji,jj,jk,jpch25,Krhs) = tr(ji,jj,jk,jpch25,Krhs)+mfecal*rn_proch2*1.5_wp*rfactr

            !proch1(ji,jj,jk)        = mfecal*rn_proch1*1e3_wp*rfactr
            !proch2(ji,jj,jk)        = mfecal*rn_proch2*1e3_wp*rfactr
            !proch3(ji,jj,jk)        = mfecal*rn_proch3*1e3_wp*rfactr
            !proch4(ji,jj,jk)        = mfecal*rn_proch4*1e3_wp*rfactr
          END DO
        ELSE
          DO jk = 1, 24
            mfecal = (grapoc(ji,jj,jk,2)+grapoc(ji,jj,jk,3))
            temch4 = min(tr(ji,jj,jk,jpch1,Kbb),mfecal*rn_botch2*-5._wp)
            tr(ji,jj,jk,jpch5,Krhs)  = tr(ji,jj,jk,jpch1,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch2,Kbb),mfecal*rn_botch2*-5._wp)
            tr(ji,jj,jk,jpch6,Krhs)  = tr(ji,jj,jk,jpch2,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch3,Kbb),mfecal*rn_botch2*-5._wp)
            tr(ji,jj,jk,jpch7,Krhs)  = tr(ji,jj,jk,jpch3,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch4,Kbb),mfecal*rn_botch2*-5._wp)
            tr(ji,jj,jk,jpch8,Krhs)  = tr(ji,jj,jk,jpch4,Krhs)-temch4*rfactr
            tr(ji,jj,jk,jpch1,Krhs)  = tr(ji,jj,jk,jpch1,Krhs)+mfecal*rn_botch1*rfactr
            tr(ji,jj,jk,jpch2,Krhs)  = tr(ji,jj,jk,jpch2,Krhs)+mfecal*rn_botch1*rfactr
            tr(ji,jj,jk,jpch3,Krhs)  = tr(ji,jj,jk,jpch3,Krhs)+mfecal*rn_botch1*rfactr
            tr(ji,jj,jk,jpch4,Krhs)  = tr(ji,jj,jk,jpch4,Krhs)+mfecal*rn_botch1*rfactr
            temch4 = min(tr(ji,jj,jk,jpch5,Kbb),mfecal*rn_botch2*-1._wp)
            tr(ji,jj,jk,jpch5,Krhs)  = tr(ji,jj,jk,jpch5,Krhs)-temch4*rfactr
            proch5(ji,jj,jk)        = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch6,Kbb),mfecal*rn_botch2*-1._wp)
            tr(ji,jj,jk,jpch6,Krhs)  = tr(ji,jj,jk,jpch6,Krhs)-temch4*rfactr
            proch6(ji,jj,jk)        = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch7,Kbb),mfecal*rn_botch3*-1._wp)
            tr(ji,jj,jk,jpch7,Krhs)  = tr(ji,jj,jk,jpch7,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch8,Kbb),mfecal*rn_botch3*-1._wp)
            tr(ji,jj,jk,jpch8,Krhs)  = tr(ji,jj,jk,jpch8,Krhs)-temch4*rfactr
            proch8(ji,jj,jk)        = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch9,Kbb),mfecal*rn_botch3*-10._wp)
            tr(ji,jj,jk,jpch9,Krhs)  = tr(ji,jj,jk,jpch9,Krhs)-temch4*rfactr
            proch9(ji,jj,jk)        = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch10,Kbb),mfecal*rn_botch3*-10._wp)
            tr(ji,jj,jk,jpch10,Krhs) = tr(ji,jj,jk,jpch10,Krhs)-temch4*rfactr
            proch10(ji,jj,jk)       = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch11,Kbb),mfecal*rn_botch3*-10._wp)
            tr(ji,jj,jk,jpch11,Krhs) = tr(ji,jj,jk,jpch11,Krhs)-temch4*rfactr
            proch11(ji,jj,jk)       = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch12,Kbb),mfecal*rn_botch3*-10._wp)
            tr(ji,jj,jk,jpch12,Krhs) = tr(ji,jj,jk,jpch12,Krhs)-temch4*rfactr
            proch12(ji,jj,jk)       = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch13,Kbb),mfecal*rn_botch3*-10._wp)
            tr(ji,jj,jk,jpch13,Krhs) = tr(ji,jj,jk,jpch13,Krhs)-temch4*rfactr
            proch13(ji,jj,jk)       = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch14,Kbb),mfecal*rn_botch2*-2._wp)
            tr(ji,jj,jk,jpch14,Krhs) = tr(ji,jj,jk,jpch14,Krhs)-temch4*rfactr
            proch14(ji,jj,jk)       = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch15,Kbb),mfecal*rn_botch2*-2._wp)
            tr(ji,jj,jk,jpch15,Krhs) = tr(ji,jj,jk,jpch15,Krhs)-temch4*rfactr
            proch7(ji,jj,jk)        = -temch4*1e3_wp*rfactr
            temch4 = min(tr(ji,jj,jk,jpch16,Kbb),mfecal*rn_botch2*-2._wp)
            tr(ji,jj,jk,jpch16,Krhs) = tr(ji,jj,jk,jpch16,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch17,Kbb),mfecal*rn_botch2*-1._wp)
            tr(ji,jj,jk,jpch17,Krhs) = tr(ji,jj,jk,jpch17,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch18,Kbb),mfecal*rn_botch2*-1._wp)
            tr(ji,jj,jk,jpch18,Krhs) = tr(ji,jj,jk,jpch18,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch19,Kbb),mfecal*rn_botch2*-1.5_wp)
            tr(ji,jj,jk,jpch19,Krhs) = tr(ji,jj,jk,jpch19,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch20,Kbb),mfecal*rn_botch2*-0.5_wp)
            tr(ji,jj,jk,jpch20,Krhs) = tr(ji,jj,jk,jpch20,Krhs)-temch4*rfactr
            temch4 = min(tr(ji,jj,jk,jpch21,Kbb),mfecal*rn_botch2*-2._wp)
            tr(ji,jj,jk,jpch21,Krhs) = tr(ji,jj,jk,jpch21,Krhs)-temch4*rfactr
            tr(ji,jj,jk,jpch22,Krhs) = tr(ji,jj,jk,jpch22,Krhs)+mfecal*rn_botch1*5._wp/6._wp*rfactr
            tr(ji,jj,jk,jpch23,Krhs) = tr(ji,jj,jk,jpch23,Krhs)+mfecal*rn_botch1*5._wp/6._wp*rfactr
            ! tr(ji,jj,jk,jpch24,Krhs) = tr(ji,jj,jk,jpch24,Krhs)+mfecal*rn_botch5*0.8379*rfactr
            ! tr(ji,jj,jk,jpch25,Krhs) = tr(ji,jj,jk,jpch25,Krhs)+mfecal*rn_botch5*0.8379*rfactr
          end do
        end if
      end do
    end do
# endif
    !
    ! N2O model
    ! ---------
    !
# if defined key_trc_n2o

    do jk = 1, nn_deun2s-1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          out3d(ji,jj,jk) = 0._wp
        end do
      end do
    end do

    do jk = nn_deun2s, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          dumn2s        = delo2(ji,jj,jk)

          ppt(ji,jj,jk) = dumn2s*rn_aoun2s

          lo2n2s = dumn2s*rn_betn2s*exp(rn_decn2s*(tr(ji,jj,jk,jpoxy,Kbb)-rn_omxn2s)/rn_omxn2s)

          tr(ji,jj,jk,jpn2s,Krhs) = tr(ji,jj,jk,jpn2s,Krhs)+(ppt(ji,jj,jk)+lo2n2s)*rfactr
          out3d(ji,jj,jk)         = lo2n2s*1e3_wp*rfactr
        end do
      end do
    end do

    if(is_output("N2SprodB")) call output_variable("N2SprodB", out3d)
    if(is_output("N2SprodA")) call output_variable("N2SprodA", ppt*1e3_wp*rfactr)
    ppt=0._wp

# endif
    !!
    !! ---------------------------
    !! Save biological diagnostics
    !! ---------------------------
    !!
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          do jl = jpdia, jpdia+jppft-1
            ppt(ji,jj,jk)  = ppt(ji,jj,jk) + prophy(ji,jj,jk,jl,1) * rfactr * 1e3_wp
            tchl(ji,jj,jk) = tchl(ji,jj,jk)+ tr(ji,jj,jk,jl+2_wp*jppft,Kbb)

            grazing(ji,jj,jk,1) = grazing(ji,jj,jk,1) + grazoo(ji,jj,jk,1,jl) * rfactr * 1e3_wp
# if defined key_trc_foram
            grazing(ji,jj,jk,2) = grazing(ji,jj,jk,2) + grazoo(ji,jj,jk,4,jl) * rfactr * 1e3_wp
            grazing(ji,jj,jk,3) = grazing(ji,jj,jk,3) + grazoo(ji,jj,jk,5,jl) * rfactr * 1e3_wp
# else
            grazing(ji,jj,jk,2) = grazing(ji,jj,jk,2) + grazoo(ji,jj,jk,2,jl) * rfactr * 1e3_wp
            grazing(ji,jj,jk,3) = grazing(ji,jj,jk,3) + grazoo(ji,jj,jk,3,jl) * rfactr * 1e3_wp
            grazing(ji,jj,jk,4) = grazing(ji,jj,jk,4) + grazoo(ji,jj,jk,4,jl) * rfactr * 1e3_wp
            grazing(ji,jj,jk,5) = grazing(ji,jj,jk,5) + grazoo(ji,jj,jk,5,jl) * rfactr * 1e3_wp
# endif
          end do
        end do
      end do
    end do

    ! CHLOROPHYLL
    if(is_output("TChl")) call output_variable("TChl", tchl)
    !
    ! PRIMARY PRODUCTION
    if(is_output("PPT")) call output_variable("PPT",    ppt)
    if(is_output("PPINT")) call output_variable("PPINT",  ppint)
    if(is_output("PPTDOC")) call output_variable("PPTDOC", pptdoc)

    if(is_output("PPT_DIA")) call output_variable("PPT_DIA", prophy(:,:,:,jpdia,1)*rfactr*1e3_wp)
    if(is_output("PPT_MIX")) call output_variable("PPT_MIX", prophy(:,:,:,jpdia+1,1)*rfactr*1e3_wp)
    if(is_output("PPT_COC")) call output_variable("PPT_COC", prophy(:,:,:,jpdia+2,1)*rfactr*1e3_wp)
    if(is_output("PPT_PIC")) call output_variable("PPT_PIC", prophy(:,:,:,jpdia+3,1)*rfactr*1e3_wp)
    if(is_output("PPT_PHA")) call output_variable("PPT_PHA", prophy(:,:,:,jpdia+4,1)*rfactr*1e3_wp)
    if(is_output("PPT_FIX")) call output_variable("PPT_FIX", prophy(:,:,:,jpdia+5,1)*rfactr*1e3_wp)

    ! TROPHIC LEVELS
    if (is_output("Detrit")) call output_variable("Detrit", trophic(:,:,:,1)*rfactr*1.e3_wp)
    if (is_output("Carniv")) call output_variable("Carniv", trophic(:,:,:,2)*rfactr*1.e3_wp)
    if (is_output("Herbiv")) call output_variable("Herbiv", trophic(:,:,:,3)*rfactr*1.e3_wp)

    ! GRAZING
    if(is_output("GRAPROPHY")) call output_variable("GRAPROPHY", grazing(:,:,:,1))
    if(is_output("GRAPTEPHY")) call output_variable("GRAPTEPHY", grazing(:,:,:,2))
    if(is_output("GRAMESPHY")) call output_variable("GRAMESPHY", grazing(:,:,:,3))
    if(is_output("GRAGELPHY")) call output_variable("GRAGELPHY", grazing(:,:,:,4))
    if(is_output("GRACRUPHY")) call output_variable("GRACRUPHY", grazing(:,:,:,5))

    if(is_output("GRAPRO")) call output_variable("GRAPRO", grazoc(:,:,:,1)*1e3_wp*rfactr)

# if defined key_trc_foram
    if(is_output("GRAFOR")) call output_variable("GRAFOR", grazoc(:,:,:,2)*1e3_wp*rfactr)
    if(is_output("GRAPTE")) call output_variable("GRAPTE", grazoc(:,:,:,3)*1e3_wp*rfactr)
    if(is_output("GRAMES")) call output_variable("GRAMES", grazoc(:,:,:,4)*1e3_wp*rfactr)
    if(is_output("profor")) call output_variable("profor", &
      & rn_forcal*mgezoo(:,:,:,2)*grazoc(:,:,:,2)*1e3_wp*rfactr)
# else
    if(is_output("GRAPTE")) call output_variable("GRAPTE", grazoc(:,:,:,2)*1e3_wp*rfactr)
    if(is_output("GRAMES")) call output_variable("GRAMES", grazoc(:,:,:,3)*1e3_wp*rfactr)
    if(is_output("GRAGEL")) call output_variable("GRAGEL", grazoc(:,:,:,4)*1e3_wp*rfactr)
# endif
      if(is_output("GRACRU")) call output_variable("GRACRU", grazoc(:,:,:,5)*1e3_wp*rfactr)

    out3d = (prophy(:,:,:,jpfix,1)+docphy(:,:,:,jpfix))*ratn2c                &
    &  *(1._wp-dinpft(:,:,:,jpfix))*rfactr*1e3_wp

    if(is_output("nitrfix")) call output_variable("nitrfix", out3d)

    if(is_output("denitr")) call output_variable("denitr", denitr(:,:,:)*rfactr*1e3_wp)
    if(is_output("DELO2")) call output_variable("DELO2",  delo2(:,:,:)*1e3_wp*rfactr)

    ! EXPORT
    if(is_output("EXP")) call output_variable("EXP",     (snkpoc+snkgoc+snkhoc)*1e3_wp*rfactr)
    if(is_output("sinksil")) call output_variable("sinksil", snkdsi(:,:,:)*1e3_wp*rfactr)
    if(is_output("ExpCO3")) call output_variable("ExpCO3",  (snkcal(:,:,:)+snkara(:,:,:))&
                                                            & *1e3_wp*rfactr)
    if(is_output("ExpARA")) call output_variable("ExpARA",  snkara(:,:,:)*1e3_wp*rfactr)
    if(is_output("proara")) call output_variable("proara",  proara(:,:,:)*rfactr*1e3_wp)
    if(is_output("prococ")) call output_variable("prococ",  rn_coccal*prophy(:,:,:,jpcoc,1)&
                                                            & *rfactr*1e3_wp)
    if(is_output("probsi")) call output_variable("probsi",  prorca3*rfactr*1e3_wp)
    if(is_output("losbsi")) call output_variable("losbsi",  losbsi*rfactr*1e3_wp)
    if(is_output("remdsi")) call output_variable("remdsi",  remdsi*rfactr*1e3_wp)

# if defined key_trc_dms
    if(is_output("dmspp")) call output_variable("dmspp",  dmspp(:,:,:))
    if(is_output("degdms")) call output_variable("degdms", degdms(:,:,:))
    if(is_output("prodms")) call output_variable("prodms", prodms(:,:,:))
# endif

# if defined key_trc_ch4
    if(is_output("PROCH1")) call output_variable("PROCH1",  proch1)
    if(is_output("PROCH2")) call output_variable("PROCH2",  proch2)
    if(is_output("PROCH3")) call output_variable("PROCH3",  proch3)
    if(is_output("PROCH4")) call output_variable("PROCH4",  proch4)
    if(is_output("PROCH5")) call output_variable("PROCH5",  proch5)
    if(is_output("PROCH6")) call output_variable("PROCH6",  proch6)
    if(is_output("PROCH7")) call output_variable("PROCH7",  proch7)
    if(is_output("PROCH8")) call output_variable("PROCH8",  proch8)
    if(is_output("PROCH9")) call output_variable("PROCH9",  proch9)
    if(is_output("PROCH10")) call output_variable("PROCH10", proch10)
    if(is_output("PROCH11")) call output_variable("PROCH11", proch11)
    if(is_output("PROCH12")) call output_variable("PROCH12", proch12)
    if(is_output("PROCH13")) call output_variable("PROCH13", proch13)
    if(is_output("PROCH14")) call output_variable("PROCH14", proch14)
# endif

    ! -----------------------------------------------------------------------------------------
    ! Demonstration on how to send fields to Python (here for temperature, salinity, oxygen,
    ! carbon export)
    ! -----------------------------------------------------------------------------------------
    call send_to_python('tos', ts(:,:,1,jp_tem,Kmm), kt)
    call send_to_python('sos', ts(:,:,1,jp_sal,Kmm), kt)
    call send_to_python('O2', tr(:,:,:,jpoxy,Kbb), kt)
    call send_to_python('EXP', (snkpoc+snkgoc+snkhoc)*1e3*rfactr, kt)

    ! -----------------------------------------------------------------------------------------
    ! Demonstration sending static fields to Python (here tmask, gphit, glamt)
    ! -----------------------------------------------------------------------------------------
    call send_to_python('tmask', tmask, kt)
    call send_to_python('gphit', gphit, kt)
    call send_to_python('glamt', glamt, kt)

  end subroutine calculate_ecosystem
end module bgcbio
