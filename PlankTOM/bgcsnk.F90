module bgcsnk
  use oce_trc, only: wp

  implicit none(type, external)

  private

  public :: compute_vertical_sinking

  private :: sink_rate, sink_rate_2

  contains

  function sink_rate(sink_speed, concentration) result(sink_rate)
    use sms_planktom, only: rjjss, rfact

    real(wp) :: sink_rate
    real(wp), intent(in) :: sink_speed, concentration

    sink_rate = sink_speed/rjjss*concentration*rfact

  end function sink_rate

  function sink_rate_2(sink_speed, concentration) result(sink_rate)
    ! Alternative sink rate function for alternative operation ordering
    ! Eventually only one version should be used, but this will change
    ! outputs
    use sms_planktom, only: rjjss, rfact

    real(wp) :: sink_rate
    real(wp), intent(in) :: sink_speed, concentration

    sink_rate = sink_speed*concentration/rjjss*rfact

  end function sink_rate

  pure function dynamic_sink_speed(particle_density, seawater_density) result(sink_speed)
    ! Sinking speed of large particles as a function of density, Buitenhuise et al, 2013
    use sms_planktom, only: rn_sisgoc, dnsmin, rn_siegoc

    real(wp) :: sink_speed
    real(wp), intent(in) :: particle_density, seawater_density

    sink_speed = rn_sisgoc*max(xdens,dnsmin)**rn_siegoc

  end function dynamic_sink_speed

  subroutine compute_vertical_sinking(Kbb, Krhs)
   !!======================================================================
   !!                       ***  ROUTINE bgcsnk  ***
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
   !!   'key_trc_dms'   :  includes the DMS cycle and fluxes
   !!   'key_trc_piic'  :  additional tracer with pre-industrial DIC
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Purpose     :  compute vertical flux of particulate matter due to gravitational sinking
   !!
   !!   Action      :  1) pelagic model
   !!                  2) sediment model
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Buitenhuis et al. 2013 doi:10.1002/gbc.20074
   !!
   !!                  Ridgwell et al., Global Biogeochemical Cycles (2002)
   !!
   !!----------------------------------------------------------------------
!
    ! parameters and commons
    use dom_oce, only: tmask, mbkt, e3t_3d
    use par_oce, only: jpkm1, ntsi, ntei, ntsj, ntej
    use zdf_oce, only: avt
    use oce, only: rhop
    use trc, only: tr
    use par_trc, only: rtrn
    use sms_planktom, only: trnsed, xvsink, alknut, calcon, dnsmin, ferat3
    use sms_planktom, only: remsed, remdoc, rempoc, remgoc, remgon, remhoc
    use sms_planktom, only: remsfe, rembfe, remufe, remdsi
    use sms_planktom, only: gbadoc, gbapoc, gbagoc, gbagon, gbahoc
    use sms_planktom, only: minfer, mowco3, moworg, mwsio2
    use sms_planktom, only: ratc2n, ratn2c, rato2c, rhoco3, rhoorg, rhsio2
    use sms_planktom, only: rfact, rfactr, rjjss
    use sms_planktom, only: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, rn_ag5doc, rn_ag6doc, &
                          & rn_ag7doc
    use sms_planktom, only: rn_ggebac, rn_ggtbac, rn_grabac, rn_gramin, rn_kmfbac, rn_kmobac
    use sms_planktom, only: rn_lysara, rn_lyscal, rn_rembac, rn_remdsi, rn_resbac, rn_retbac
    use sms_planktom, only: rn_scmfer, rn_scofer, rn_siegoc, rn_sisgoc, rn_snkhoc, rn_snkpoc
    use sms_planktom, only: snkpoc, snksfe, snkgoc, snkgon, snkmax, snkbfe, snkdsi, snkcal, snkara,&
                          & snkhoc, snkufe
    use sms_planktom, only: xagg, xaggfe, xaggdoc, xaggdoc2
    use sms_planktom, only: tgfunc, bactge, tsnbio, ubafer, rbafer, resbac, ligfer, xscave
    use sms_planktom, only: aksp, aksara, co3
    use par_planktom, only: jpara, jpbac, jpbfe, jpcal, jpdic, jpdin, jpdoc, jpdsi, jpfer, jpgon
    use par_planktom, only: jpgoc, jphoc, jpoxy, jppo4, jppoc, jpsfe, jpsil, jptal, jpufe
    use iom, only: iom_use, iom_put
    !
    ! local variables
    integer, intent(in) :: Kbb, Krhs
    integer  :: ji, jj, jk, jl
    real(wp) :: bacfer, omeara, omecal
    real(wp) :: remara, remco3, remik, sedflx, siremin, totprt
    real(wp) :: sink_speed
    real(wp) :: snkspd(jpdsi:jphoc)
    real(wp) :: xagg1, xagg2, xagg3, xagg4, xdens, xfeequi, xkeq, xlam1b
    real(wp) :: zdenom
    real(wp) :: xlibad, xlibas, zbldmd, xcldmd
    real(wp) :: zsi_eq, zsi_sat, zlambda_psi
    real(wp) :: particle_density, seawater_density, sink_speed
    !
#  include "domzgr_substitute.h90"
    !!
    !!---------------------------------------------------------------------
    !! Pelagic model
    !!---------------------------------------------------------------------
    !!
    ! Computation of the vertical sinking speed
    ! -----------------------------------------
    !
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          !
          ! Sinking flux of pFe, POC, GOC, BSi, and CAL
          ! ---------------------------------------------------------------------
          !
          !    these water column equations are also used in the sediment model, so WHEN YOU CHANGE
          !    THE EQUATIONS THAT FOLLOW, CHANGE THE SEDIMENT MODEL BELOW AS WELL
          !
          ! ---------------------------------------------------------------------
          !
          snkpoc(ji,jj,jk+1) = sink_rate(rn_snkpoc, tr(ji,jj,jk,jppoc,Kbb))*tmask(ji,jj,jk+1)
          snksfe(ji,jj,jk+1) = sink_rate(rn_snkpoc, tr(ji,jj,jk,jpsfe,Kbb))*tmask(ji,jj,jk+1)
          !
          ! rn_siegoc and rn_sisgoc are derived by fitting sinking speeds calculated with the
          ! sedimentation function of Buitenhuis et al. (2001) to an exponential function
          !
          ! snkmax is calculated in trcini_planktom.F90 to achieve a CFL condition
          ! ----------------------------------------------------------------------
          !
          ! calculate the density of large particles
          particle_density = (tr(ji,jj,jk,jpgoc,Kbb)*moworg+tr(ji,jj,jk,jpcal,Kbb)*mowco3    &
          &   +tr(ji,jj,jk,jpara,Kbb)*mowco3                                        &
          &   +tr(ji,jj,jk,jpdsi,Kbb)*mwsio2)*1e6_wp/                                  &
          &   MAX(tr(ji,jj,jk,jpgoc,Kbb)*moworg/rhoorg                              &
          &   +tr(ji,jj,jk,jpcal,Kbb)*mowco3/rhoco3                                 &
          &   +tr(ji,jj,jk,jpara,Kbb)*mowco3/rhoco3                                 &
          &   +tr(ji,jj,jk,jpdsi,Kbb)*mwsio2/rhsio2,rtrn)
          seawater_density = rhop(ji,jj,jk)*1000._wp
          !
          ! calculate the sinking speed of big particles
          sink_speed = min(dynamic_sink_speed(particle_density, seawater_density), snkmax(jk))
          xvsink(ji,jj,jk) = sink_speed
          !
          ! calculate the sedimentation of big particles and mineral content
          snkgoc(ji,jj,jk+1) = sink_rate(sink_speed, tr(ji,jj,jk,jpgoc,Kbb))*tmask(ji,jj,jk+1)
          snkgon(ji,jj,jk+1) = sink_rate(sink_speed, tr(ji,jj,jk,jpgon,Kbb))*tmask(ji,jj,jk+1)
          !
          snkbfe(ji,jj,jk+1) = sink_rate(sink_speed, tr(ji,jj,jk,jpbfe,Kbb))*tmask(ji,jj,jk+1)
          !
          snkdsi(ji,jj,jk+1) = sink_rate_2(sink_speed, tr(ji,jj,jk,jpdsi,Kbb))*tmask(ji,jj,jk+1)
          !
          snkcal(ji,jj,jk+1) = sink_rate_2(sink_speed, tr(ji,jj,jk,jpcal,Kbb))*tmask(ji,jj,jk+1)
          snkara(ji,jj,jk+1) = sink_rate_2(sink_speed, tr(ji,jj,jk,jpara,Kbb))*tmask(ji,jj,jk+1)
          snkhoc(ji,jj,jk+1) = sink_rate(rn_snkhoc, tr(ji,jj,jk,jphoc,Kbb))*tmask(ji,jj,jk+1)
          snkufe(ji,jj,jk+1) = sink_rate(rn_snkhoc, tr(ji,jj,jk,jpufe,Kbb))*tmask(ji,jj,jk+1)
        end do
      end do
    end do
    !
    ! Exchange between organic matter compartments due to coagulation/disaggregation
    ! ------------------------------------------------------------------------------
    !
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          !
          ! Part I : Coagulation dependent on turbulence
          ! --------------------------------------------
          !
          xagg1 = rn_ag1poc/rjjss*rfact*min(avt(ji,jj,jk)/5.e-4_wp,1._wp)*tr(ji,jj,jk,jppoc,Kbb)**2
          xagg2 = rn_ag2poc/rjjss*rfact*min(avt(ji,jj,jk)/5.e-4_wp,1._wp)               &
          &   *tr(ji,jj,jk,jppoc,Kbb)*tr(ji,jj,jk,jpgoc,Kbb)
          !
          ! Aggregation of small into large particles
          !
          ! Part II : Differential settling
          ! -----------------------------------------
          !
          xagg3 = rn_ag3poc/rjjss*rfact*tr(ji,jj,jk,jppoc,Kbb)*tr(ji,jj,jk,jpgoc,Kbb)
          xagg4 = rn_ag4poc/rjjss*rfact*tr(ji,jj,jk,jppoc,Kbb)**2
          !
          xagg(ji,jj,jk)   = xagg1+xagg2+xagg3+xagg4
          xaggfe(ji,jj,jk) = xagg(ji,jj,jk)*tr(ji,jj,jk,jpsfe,Kbb)/              &
          &                    (tr(ji,jj,jk,jppoc,Kbb)+rtrn)*tmask(ji,jj,jk)
          !
          ! Aggregation of DOC to small and large particles
          ! -----------------------------------------------
          !
          xaggdoc(ji,jj,jk) = (rn_ag5doc*tr(ji,jj,jk,jpdoc,Kbb)                  &
          &   +rn_ag7doc*tr(ji,jj,jk,jppoc,Kbb))/rjjss*rfact                       &
          &   *min(avt(ji,jj,jk)/5.e-4_wp,1._wp)*tr(ji,jj,jk,jpdoc,Kbb)*tmask(ji,jj,jk)
          xaggdoc2(ji,jj,jk)=rn_ag6doc*tr(ji,jj,jk,jpgoc,Kbb)*rfact              &
          &   /rjjss*min(avt(ji,jj,jk)/5.e-4_wp,1._wp)*tr(ji,jj,jk,jpdoc,Kbb)            &
          &   *tmask(ji,jj,jk)
        end do
      end do
    end do
    !
    do jk = 1, jpkm1
      do jj = ntsj, ntej
        do ji = ntsi, ntei
          !
          ! TOC remineralization. Depends on temperature and nutrients
          ! ----------------------------------------------------------
          !
          zdenom = rn_kmobac+gbadoc*tr(ji,jj,jk,jpdoc,Kbb)                        &
          &   +gbapoc*tr(ji,jj,jk,jppoc,Kbb)                                        &
          &   +gbagoc*tr(ji,jj,jk,jpgoc,Kbb)                                        &
          &   +gbahoc*tr(ji,jj,jk,jphoc,Kbb)
          remik = rn_grabac/rjjss*rfact*tmask(ji,jj,jk)                           &
          &   *tgfunc(ji,jj,jk,jpbac)                                               &
          &   *(tr(ji,jj,jk,jpoxy,Kbb)+3.e-6_wp)/(10.e-6_wp+tr(ji,jj,jk,jpoxy,Kbb))       &
          &   *tr(ji,jj,jk,jpbac,Kbb)
          !
          ! remineralization of DOC
          remdoc(ji,jj,jk) = remik*gbadoc*tr(ji,jj,jk,jpdoc,Kbb)/zdenom
          !
          ! remineralization of POC
          !   these water column equations are also used in the sediment model, so WHEN YOU CHANGE
          !   THE EQUATIONS THAT FOLLOW, CHANGE THE SEDIMENT MODEL BELOW AS WELL
          !
          remik = rn_grabac/rjjss*rfact*tmask(ji,jj,jk)                           &
          &   *tgfunc(ji,jj,jk,jpbac)                                               &
          &   *(tr(ji,jj,jk,jpoxy,Kbb)+3.e-6_wp)/(10.e-6_wp+tr(ji,jj,jk,jpoxy,Kbb))       &
          &   *max(tr(ji,jj,jk,jpbac,Kbb),rn_rembac)
          rempoc(ji,jj,jk) = remik*gbapoc*tr(ji,jj,jk,jppoc,Kbb)/zdenom
          !
          ! remineralization of GOC and HOC
          remgoc(ji,jj,jk) = remik*gbagoc*tr(ji,jj,jk,jpgoc,Kbb)/zdenom
          remgon(ji,jj,jk) = remik*gbagon*tr(ji,jj,jk,jpgon,Kbb)/zdenom
          remhoc(ji,jj,jk) = remik*gbahoc*tr(ji,jj,jk,jphoc,Kbb)/zdenom
          !
          ! remineralization of iron in POC, GOC and HOC
          remsfe(ji,jj,jk) = remik*gbapoc*tr(ji,jj,jk,jpsfe,Kbb)/zdenom
          rembfe(ji,jj,jk) = remik*gbagoc*tr(ji,jj,jk,jpbfe,Kbb)/zdenom
          remufe(ji,jj,jk) = remik*gbahoc*tr(ji,jj,jk,jpufe,Kbb)/zdenom
          !
          bactge(ji,jj,jk) = rn_ggebac-rn_ggtbac*tsnbio(ji,jj,jk,1)
          !
          ! Fe that is taken up by bacteria minus what is available in DOFe, sPOFe and bPOFe
          bacfer = bactge(ji,jj,jk)*ferat3*(remdoc(ji,jj,jk)                      &
          &   +rempoc(ji,jj,jk)+remgoc(ji,jj,jk)+remhoc(ji,jj,jk))                  &
          &   -remsfe(ji,jj,jk)-rembfe(ji,jj,jk)-remufe(ji,jj,jk)
          !
          ! If there is not enough Fe in DOFe, sPOFe and bPOFe, then take up dissolved Fe
          ubafer(ji,jj,jk) = &
                    & max(bacfer*tr(ji,jj,jk,jpfer,Kbb)/(tr(ji,jj,jk,jpfer,Kbb)+rn_kmfbac),0._wp)
          !
          ! If there is not enough dissolved Fe, then decrease ggebac
          bactge(ji,jj,jk) = min(bactge(ji,jj,jk),                                &
          &   (ubafer(ji,jj,jk)+remsfe(ji,jj,jk)+rembfe(ji,jj,jk)                   &
          &   +remufe(ji,jj,jk))/max((remdoc(ji,jj,jk)+rempoc(ji,jj,jk)             &
          &   +remgoc(ji,jj,jk)+remhoc(ji,jj,jk))*ferat3,minfer))
          !
          ! Fe in excess of that taken up by bacteria
          rbafer(ji,jj,jk) = max(-bacfer,0._wp)
          resbac(ji,jj,jk) = rn_resbac*(rn_retbac**tsnbio(ji,jj,jk,1))            &
          &   /rjjss*rfact*max(tr(ji,jj,jk,jpbac,Kbb)-1e-10_wp,0._wp)*tmask(ji,jj,jk)
          !
          ! Remineralisation rate of BSi dependent on T and O2
          ! New PISCES-v2 dissolution scheme
          ! ------------------------------------------------------------------
          !
          !    - the equations and coefficients for zsi_eq and zlamda_psi come from Ridgwell et al.,
          !      Global Biogeochemical Cycles (2002) (eqs. 6 and 8, resp.)
          !
          ! ------------------------------------------------------------------
          !
          zsi_eq = 10_wp**(6.44_wp - 968.0_wp/(tsnbio(ji,jj,jk,1) + 273.15_wp))
          !
          ! make sure zsi_sat is always non-negative
          ! jpsil is in mol/L but zsi_eq is in umol/L
          zsi_sat     = max(0.0_wp, (zsi_eq - tr(ji,jj,jk,jpsil,Kbb) * 1e6_wp) / zsi_eq)
          zlambda_psi = rn_remdsi * (0.225_wp * (1_wp + tsnbio(ji,jj,jk,1) / 15.0_wp) * zsi_sat    &
          &   + 0.775_wp * ((1_wp + tsnbio(ji,jj,jk,1) / 400.0_wp)**4 * zsi_sat)**9)
          !
          siremin = zlambda_psi / rjjss * rfact * tmask(ji,jj,jk)
          remdsi(ji,jj,jk) = siremin*tr(ji,jj,jk,jpdsi,Kbb)
          !
          ! Scavenging rate of iron based on Parekh et al., GBC 2005
          ! as implemented by Aumont & Bopp GBC 2006
          ! --------------------------------------------------------
          !
          xkeq = 10**(17.27_wp &
            & - 1565.7_wp / (273.15_wp + tsnbio(ji,jj,jk,1) + (1._wp-tmask(ji,jj,jk))*20._wp))
          !
          xfeequi = (-(1._wp+ligfer(jj,jk)*xkeq-xkeq*tr(ji,jj,jk,jpfer,Kbb))+                &
          &           ((1._wp+ligfer(jj,jk)*xkeq-xkeq*tr(ji,jj,jk,jpfer,Kbb))**2               &
          &           +4._wp*tr(ji,jj,jk,jpfer,Kbb)*xkeq)**0.5_wp)/(2._wp*xkeq)
          totprt  = tr(ji,jj,jk,jppoc,Kbb)+tr(ji,jj,jk,jpgoc,Kbb)                         &
          &           +tr(ji,jj,jk,jphoc,Kbb)+tr(ji,jj,jk,jpcal,Kbb)+tr(ji,jj,jk,jpdsi,Kbb)
          xlam1b  = rn_scmfer+rn_scofer*totprt*1e6_wp
          !
          xscave(ji,jj,jk) = xfeequi*xlam1b/rjjss*rfact*tmask(ji,jj,jk)
# if defined key_trc_dms
          !
          ! Bacterial production and degradation of DMS(Pd)
          ! -----------------------------------------------
          !
          zbldmd = min(1._wp, max(0.66_wp,1._wp-(etot(ji,jj,jk)/rn_etomax)**6._wp+0.18_wp))
          xlibad = min(xlimbac(ji,jj,jk),tr(ji,jj,jk,jpdmd,Kbb)/                  &
          &          (tr(ji,jj,jk,jpdmd,Kbb)+rn_xkdmd))*zbldmd
          !
          ! Cleavage of dmspd
          ! -----------------
          !
          xcldmd = rn_xcldmd*rfact/rjjss*tr(ji,jj,jk,jpdmd,Kbb)
          !
          degdmd(ji,jj,jk) = 2_wp*rn_grabac*xlibad                           &
          &   *1.12_wp**(tsnbio(ji,jj,jk,1))*2._wp*tr(ji,jj,jk,jpbac,Kbb)         &
          &   *rfact/rjjss*tr(ji,jj,jk,jpdmd,Kbb)
          !
          dmddms(ji,jj,jk) = rn_dmsyld*degdmd(ji,jj,jk)+xcldmd
          degdmd(ji,jj,jk) = degdmd(ji,jj,jk)+xcldmd
          xlibas = min(xlimbac(ji,jj,jk), tr(ji,jj,jk,jpdms,Kbb)/         &
          &          (tr(ji,jj,jk,jpdms,Kbb)+rn_xkdms))*zbldmd
          !
          ! Photolysis of dms
          ! -----------------
          !
          degdms(ji,jj,jk) = 2_wp*(rn_grabac*xlibas                          &
          &   *1.12_wp**(tsnbio(ji,jj,jk,1))*0.6_wp*tr(ji,jj,jk,jpbac,Kbb)        &
          &   +rn_xpodms*etot(ji,jj,jk))*rfact/rjjss*tr(ji,jj,jk,jpdms,Kbb)
# endif
        end do
      end do
    end do
    !!
    !! ---------------------------------------------------------------------
    !! Apply the sediment model described in the PlankTOM12.2 manual (September 2023)
    !! ---------------------------------------------------------------------
    !!
    !!   These sediment equations are also used in the water column model, so WHEN YOU CHANGE THE
    !!   EQUATIONS THAT FOLLOW, CHANGE THE WATER COLUMN MODEL ABOVE AS WELL
    !!
    !!   Calculate the sediment remineralisation as a function of T, BAC, and OXY, using values in
    !!   overlying water (because we do not calculate T, BAC and OXY in the sediment). This uses the
    !!   same remineralisation formulation and rates as for particles in the open water.
    !!
    !! ---------------------------------------------------------------------
    !!
    do jj = ntsj, ntej
      do ji = ntsi, ntei
        !
        ! Sinking fluxes out of water layer above sediment
        jk = max(2,mbkt(ji,jj))-1
        !
        ! First calculate the remineralisation rate for carbon and iron (both remid) and silica
        ! (siremin)
        ! ------------------------------------------------------------------------------------------
        !
        remik = rn_grabac/rjjss*tmask(ji,jj,jk)*tgfunc(ji,jj,jk,jpbac)                  &
        &   *(tr(ji,jj,jk,jpoxy,Kbb)+3.e-6_wp)/(10.e-6_wp+tr(ji,jj,jk,jpoxy,Kbb))               &
        &   *max(tr(ji,jj,jk,jpbac,Kbb),rn_rembac)
        !
        ! use the water column remineralisation rate for sediment too
        zsi_eq      = 10_wp**(6.44_wp - 968.0_wp/(tsnbio(ji,jj,jk,1) + 273.15_wp))
        zsi_sat     = max(0.0_wp, (zsi_eq - tr(ji,jj,jk,jpsil,Kbb) * 1e6_wp) / zsi_eq)
        zlambda_psi = rn_remdsi * (0.225_wp * (1_wp + tsnbio(ji,jj,jk,1) / 15.0_wp) * zsi_sat    &
        &   + 0.775_wp * ((1_wp + tsnbio(ji,jj,jk,1) / 400.0_wp)**4.0_wp * zsi_sat)**9)
        !
        siremin = zlambda_psi / rjjss * rfact * tmask(ji,jj,jk)
        !
        ! Then apply remineralisation rate to all POM pools in the sediment
        ! There is no DOC in the sediment
        ! -----------------------------------------------------------------
        !
        zdenom = rn_kmobac+gbapoc*trnsed(ji,jj,jppoc)                           &
        &   +gbagoc*trnsed(ji,jj,jpgoc)+gbahoc*trnsed(ji,jj,jphoc)
        !
        remsed(ji,jj,jppoc) = remik*gbapoc*trnsed(ji,jj,jppoc)/zdenom
        remsed(ji,jj,jpgoc) = remik*gbagoc*trnsed(ji,jj,jpgoc)/zdenom
        remsed(ji,jj,jpgon) = remik*gbagon*trnsed(ji,jj,jpgon)/zdenom
        remsed(ji,jj,jphoc) = remik*gbahoc*trnsed(ji,jj,jphoc)/zdenom
        remsed(ji,jj,jpsfe) = remik*gbapoc*trnsed(ji,jj,jpsfe)/zdenom
        remsed(ji,jj,jpbfe) = remik*gbagoc*trnsed(ji,jj,jpbfe)/zdenom
        remsed(ji,jj,jpufe) = remik*gbahoc*trnsed(ji,jj,jpufe)/zdenom
        remsed(ji,jj,jpdsi) = siremin*trnsed(ji,jj,jpdsi)
        !
        ! Calculate dissolution rates for calcite and aragonite, and apply this to the calcite and
        ! aragonite particulate pools
        ! ---------------------------------------------------------------------
        !
        omecal = co3(ji,jj,jk)*calcon/aksp(ji,jj,jk)
        remsed(ji,jj,jpcal) = max(trnsed(ji,jj,jpcal)*rn_lyscal/rjjss*(1._wp-omecal),0._wp)
        omeara = co3(ji,jj,jk)*calcon/aksara(ji,jj,jk)
        remsed(ji,jj,jpara) = max(trnsed(ji,jj,jpara)*rn_lysara/rjjss*(1._wp-omeara),0._wp)
        !
        ! Calculate the sinking rate of POM pools
        ! ---------------------------------------
        !
        particle_density = (tr(ji,jj,jk,jpgoc,Kbb)*moworg+tr(ji,jj,jk,jpcal,Kbb)*mowco3    &
        &   +tr(ji,jj,jk,jpara,Kbb)*mowco3                                        &
        &   +tr(ji,jj,jk,jpdsi,Kbb)*mwsio2)*1e6_wp/                                  &
        &   MAX(tr(ji,jj,jk,jpgoc,Kbb)*moworg/rhoorg                              &
        &   +tr(ji,jj,jk,jpcal,Kbb)*mowco3/rhoco3                                 &
        &   +tr(ji,jj,jk,jpara,Kbb)*mowco3/rhoco3                                 &
        &   +tr(ji,jj,jk,jpdsi,Kbb)*mwsio2/rhsio2,rtrn)
        seawater_density = rhop(ji,jj,jk)*1000._wp
        !
        ! calculate the sinking speed of big particles
        sink_speed = min(dynamic_sink_speed(particle_density, seawater_density), snkmax(jk))
        snkspd = sink_speed/rjjss
        snkspd(jppoc) = rn_snkpoc/rjjss
        snkspd(jpsfe) = rn_snkpoc/rjjss
        snkspd(jphoc) = rn_snkhoc/rjjss
        snkspd(jpufe) = rn_snkhoc/rjjss
        !
        ! Calculate the concentration of the POM pools in the sediment (trnsed), which is the old
        ! pool minus remineralisation plus sinking, and takes it out of the above water. Decrease
        ! the remnineralisation (remsed) if there is not enough mass in the sediment
        ! ------------------------------------------------------------------------------------------
        !
        DO jl = jpdsi, jphoc
          sedflx = snkspd(jl)*tr(ji,jj,jk,jl,Kbb)*tmask(ji,jj,jk)/e3t_0(ji,jj,jk)
          remsed(ji,jj,jl) = max(min((trnsed(ji,jj,jl)-rn_gramin)*rfactr                &
          &     +sedflx,remsed(ji,jj,jl)),0._wp)
          tr(ji,jj,jk,jl,Krhs) = tr(ji,jj,jk,jl,Krhs)-sedflx
          trnsed(ji,jj,jl) = trnsed(ji,jj,jl)+(sedflx-remsed(ji,jj,jl))*rfact
        END DO
        !
        ! Nutrients are instantaneously added to the overlying water
        ! ----------------------------------------------------------
        !
        tr(ji,jj,jk,jpsil,Krhs) = tr(ji,jj,jk,jpsil,Krhs)+remsed(ji,jj,jpdsi)
        tr(ji,jj,jk,jppo4,Krhs) = tr(ji,jj,jk,jppo4,Krhs)+(remsed(ji,jj,jppoc)          &
        &   +remsed(ji,jj,jpgon)*ratc2n+remsed(ji,jj,jphoc))
        remik = remsed(ji,jj,jppoc)+remsed(ji,jj,jpgoc)+remsed(ji,jj,jphoc)
        sedflx = min(remik*rato2c,tr(ji,jj,jk,jpoxy,Kbb)*rfactr)
        tr(ji,jj,jk,jpoxy,Krhs) = tr(ji,jj,jk,jpoxy,Krhs)-sedflx
        !
        ! in contrast to the water column, denitrification starts when O2=0
        tr(ji,jj,jk,jpdin,Krhs) = tr(ji,jj,jk,jpdin,Krhs)+(0.8_wp*(sedflx-remik*rato2c)    &
        &   +(remsed(ji,jj,jppoc)+remsed(ji,jj,jphoc))*ratn2c                             &
        &   +remsed(ji,jj,jpgon))
        !
        tr(ji,jj,jk,jpfer,Krhs) = tr(ji,jj,jk,jpfer,Krhs)+(remsed(ji,jj,jpsfe)          &
        &   +remsed(ji,jj,jpbfe)+remsed(ji,jj,jpufe))
        !
        tr(ji,jj,jk,jpdic,Krhs) = tr(ji,jj,jk,jpdic,Krhs)+(remik                        &
        &   +remsed(ji,jj,jpcal)+remsed(ji,jj,jpara))
# if defined key_trc_piic
        !
        ! apply sediment model to pre-industrial DIC
        tr(ji,jj,jk,jppiic,Krhs) = tr(ji,jj,jk,jppiic,Krhs)+(remik                      &
        &   +remsed(ji,jj,jpcal)+remsed(ji,jj,jpara))
# endif
        tr(ji,jj,jk,jptal,Krhs) = tr(ji,jj,jk,jptal,Krhs)+(-alknut*remik                &
        &   +2._wp*remsed(ji,jj,jpcal)+2._wp*remsed(ji,jj,jpara))
      end do
    end do
    !
    IF(iom_use("vsink"))     CALL iom_put("vsink",     xvsink/rjjss)
    IF(iom_use("remdsised")) CALL iom_put("remdsised", remsed(:,:,jpdsi)*1e3_wp)
    !
    !
    !!======================================================================
  END SUBROUTINE compute_vertical_sinking
end module bgcsnk
