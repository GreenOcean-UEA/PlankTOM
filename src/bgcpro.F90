module bgcpro
   implicit none(type, external)

   private

   public compute_production

contains
   SUBROUTINE compute_production(kt, Kbb)

      ! begin-doc
   !!======================================================================
   !!                       ***  ROUTINE bgcpro  ***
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
   !!   Purpose     :  compute the phytoplankton production depending on light, temperature, and
   !!                  nutrient availability for all Plankton Functional Types (PFTs)
   !!
   !!   External    :  etot used here is calculated in traqsr.F90
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!                  Manizza et al. 2005 (doi:10.1029/2004GL020778)
   !!
   !!                  Buitenhuis and Geider, Limnology and Oceanography (2010)
   !!
   !!                  Le Quere et al., Biogeosciences (2016)
   !!
   !!                  Treguer et al., Biogeosciences (2021)
   !!
   !!----------------------------------------------------------------------
      ! end-doc
!
! parameters and commons
      USE trc, only: numnat_ref, etot    !  TOP variables
      USE trp_trc, only: tr, rtrn        !  passive tracers
      !  sms trends
      USE sms_planktom, only: pcmax, tgfunc, stofoo, xlimbac, xlimpft, dinpft,       &
         &   prophy, docphy, prorca3, rjjss, rfact,                                  &
         &   rn_mumpft, rn_resphy, rn_kmpphy, rn_kmnphy, rn_kmfphy, rn_sildia,       &
         &   rn_kmpbac, rn_kmfbac, rn_kmobac, rn_munfix,                             &
         &   rn_qmaphy, rn_qmiphy, rn_qopphy, rn_rhfphy,                             &
         &   rn_alpphy, rn_docphy, rn_domphy, rn_thmphy,                             &
         &   rn_ferbsi, rn_silbsi, rn_kmsbsi, rn_bsidia,                             &
         &   lim2mmfe, lim3fe, lim4po4, lim5si, lim6din, lim8light
      use par_planktom, only: jpdia, jppft, jpcru, jppo4, jpsil, jpdin, jpfer,       &
         &   jpdoc, jpfix, jpmix, jpcoc, jppic, jppha
      USE oce_trc, only: wp, jpkm1, nit000, lwp, lwm, numout, tmask,   &  !  ocean variables
         &   ntsi, ntsj, ntei, ntej
      USE lib_mpp, only: load_nml, ctl_nam    !  distributed memory computing library
      use output, only: is_output, output_variable
!
      INTEGER, INTENT(in) :: kt, Kbb
!
! local variables
      INTEGER :: ji, jj, jk, jl, ios
      REAL(wp) :: silpot1, silpot2, silfac, ysopt
      REAL(wp) :: dinlim, docpro, pctnut
!
      REAL(wp) :: xlimb1                      !  PO4 limitation of bacteria
      REAL(wp) :: xlimb2                      !  iron limitation of bacteria
      REAL(wp) :: xlimb3                      !  DOC limitation of bacteria
!
      REAL(wp) :: xlim1                       !  iron quota limitation of maximumm iron uptake rate
      REAL(wp) :: xlim2(jpdia:jpdia + jppft - 1)  !  iron uptake limitation
      REAL(wp) :: xlim3                       !  iron quota limitation of photosynthesis
      REAL(wp) :: xlim4(jpdia:jpdia + jppft - 1)  !  PO4 limitation
      REAL(wp) :: xlim5(jpdia:jpdia + jppft - 1)  !  silicate limitation
      REAL(wp) :: xlim6(jpdia:jpdia + jppft - 1)  !  NO3 limitation
      REAL(wp) :: xlim8                       !  light limitation
!
      REAL(wp) :: pcphot(jpdia:jpdia + jppft - 1), quopfe(jpdia:jpdia + jppft - 1)
      REAL(wp) :: rhochl(jpdia:jpdia + jppft - 1), vcfer(jpdia:jpdia + jppft - 1)
      REAL(wp) :: perfrm(jpdia:jpdia + jppft - 1)
!
      LOGICAL :: ln_lop  !  calculate limits of phytoplankton
      CHARACTER(LEN=256) :: cios_msg
      NAMELIST /namtrc_lop/ ln_lop
!
! Read namelist for limits of phytoplankton
! -----------------------------------------
!
      CALL load_nml(numnat_ref, "namelist_top_ref", numout, lwm)
      READ (numnat_ref(MAX(INDEX(numnat_ref, "&namtrc_lop "), 1):), namtrc_lop,   &
      &   IOSTAT=ios, IOMSG=cios_msg)
      CALL ctl_nam(ios, "namtrc_lop (ref)", .TRUE.)
!
! output on first timestep only
      IF (kt == nit000) THEN
         IF (lwp) THEN
            WRITE (numout, *)
            WRITE (numout, *) "limits of phytoplankton"
            WRITE (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~"

            IF (ln_lop) THEN
               WRITE (numout, *) "ln_lop = TRUE : calculating limits of phytoplankton"
            ELSE
               WRITE (numout, *) "ln_lop = FALSE : do not calculate limits of phytoplankton"
            END IF

            WRITE (numout, *)
            CALL FLUSH (numout)
         END IF
      END IF
!
! Initialisation of variables
! ----------------------------
!
! calculate the maximum photosynthesis rate
      DO jl = jpdia, jpdia + jppft - 1
         pcmax(jl) = rn_mumpft(jl)*(1 + rn_resphy(jl))/rjjss
      END DO
!
! set silicate limitation to 1 for non-diatoms
      DO jl = jpdia + 1, jpdia + jppft - 1
         xlim5(jl) = 1
      END DO
      IF (lwp) CALL FLUSH (numout)
!
      DO jk = 1, jpkm1
      DO jj = ntsj, ntej
      DO ji = ntsi, ntei
!!
!! -------------------------------------------------------------------
!! Calculate growth rate for all PFTs.
!! -------------------------------------------------------------------
!!
!!   First calculate the nutrient limitation, then calculate the iron-light limitation
!!   Note that Diatoms and N2 fixers have specific requirements
!!
!! -------------------------------------------------------------------
!!
! Michaelis-Menten limitation term for nutrients
! ----------------------------------------------
!
! Diatoms (DIA)
! -------------
!
         jl = jpdia
!
! michaelis menten P
         xlim4(jl) = tr(ji, jj, jk, jppo4, Kbb)/(tr(ji, jj, jk, jppo4, Kbb) + rn_kmpphy(jl))
!
! michaelis menten Si
         xlim5(jl) = tr(ji, jj, jk, jpsil, Kbb)/(tr(ji, jj, jk, jpsil, Kbb) + rn_sildia)
!
! michaelis menten N
         xlim6(jl) = tr(ji, jj, jk, jpdin, Kbb)/(tr(ji, jj, jk, jpdin, Kbb) + rn_kmnphy(jl))
!
         IF (ln_lop) THEN
            lim4po4(ji, jj, jk, jl - jpcru) = xlim4(jl)
            lim5si(ji, jj, jk, jl - jpcru) = xlim5(jl)
            lim6din(ji, jj, jk, jl - jpcru) = xlim6(jl)
         END IF
!
! MIX, COC, PIC, PHA
! ------------------
!
         DO jl = jpdia + 1, jpdia + jppft - 2
!
! michaelis menten P
            xlim4(jl) = tr(ji, jj, jk, jppo4, Kbb)/(tr(ji, jj, jk, jppo4, Kbb) + rn_kmpphy(jl))
!
! michaelis menten N
            xlim6(jl) = tr(ji, jj, jk, jpdin, Kbb)/(tr(ji, jj, jk, jpdin, Kbb) + rn_kmnphy(jl))
!
            IF (ln_lop) THEN
               lim4po4(ji, jj, jk, jl - jpcru) = xlim4(jl)
               lim6din(ji, jj, jk, jl - jpcru) = xlim6(jl)
            END IF
         END DO
!
! Michaelis-Menten limitation term for nutrients for bacteria - for use in degradation of DMS
         xlimb1 = tr(ji, jj, jk, jppo4, Kbb)/(tr(ji, jj, jk, jppo4, Kbb) + rn_kmpbac)
         xlimb2 = tr(ji, jj, jk, jpfer, Kbb)/(tr(ji, jj, jk, jpfer, Kbb) + rn_kmfbac)
         xlimb3 = tr(ji, jj, jk, jpdoc, Kbb)/(tr(ji, jj, jk, jpdoc, Kbb) + rn_kmobac)
         xlimbac(ji, jj, jk) = min(xlimb1, xlimb2, xlimb3)
!
! N2 fixers (FIX)
! ---------------
!
         jl = jpfix
!
! michaelis menten P
         xlim4(jl) = tr(ji, jj, jk, jppo4, Kbb)/(tr(ji, jj, jk, jppo4, Kbb) + rn_kmpphy(jl))
         dinlim = tr(ji, jj, jk, jpdin, Kbb)/(tr(ji, jj, jk, jpdin, Kbb) + rn_kmnphy(jl))
!
! michaelis menten N
         xlim6(jl) = dinlim + rn_munfix*(1 - dinlim)
         dinpft(ji, jj, jk, jl) = dinlim/(xlim6(jl) + rtrn)*tmask(ji, jj, jk)
!
         IF (ln_lop) THEN
            lim4po4(ji, jj, jk, jl - jpcru) = xlim4(jl)
            lim6din(ji, jj, jk, jl - jpcru) = xlim6(jl)
         END IF
!
! All phytoplankton PFTs
! ----------------------
!
         DO jl = jpdia, jpdia + jppft - 1
!
! quota model for Fe-light (based on Buitenhuis and Geider, L&O 2010)
! -------------------------------------------------------------------
!
            stofoo(ji, jj, jk, jl, 2) = tr(ji, jj, jk, jl + jppft, Kbb)       &
               &   /(tr(ji, jj, jk, jl, Kbb) + rtrn)
            stofoo(ji, jj, jk, jl, 3) = tr(ji, jj, jk, jl + 2*jppft, Kbb)     &
               &   /(tr(ji, jj, jk, jl, Kbb) + rtrn)
            quopfe(jl) = max(min(stofoo(ji, jj, jk, jl, 2), rn_qmaphy(jl)), rn_qmiphy(jl))
!
            xlim1 = (rn_rhfphy(jl)*rn_qmaphy(jl) - rn_qmaphy(jl))*                          &
        &     (rn_qmaphy(jl) - quopfe(jl))/(rn_qmaphy(jl) - rn_qmiphy(jl)) + rn_qmaphy(jl)
            xlim2(jl) = tr(ji, jj, jk, jpfer, Kbb)/(tr(ji, jj, jk, jpfer, Kbb) + rn_kmfphy(jl))
            xlim3 = min((quopfe(jl) - rn_qmiphy(jl))/(rn_qopphy(jl) - rn_qmiphy(jl)), 1._wp)
!
            IF (ln_lop) THEN
               lim3fe(ji, jj, jk, jl - jpcru) = xlim3
            END IF
!
            xlimpft(ji, jj, jk, jl) = min(xlim4(jl), xlim5(jl), xlim6(jl), xlim3)
!
! Fe uptake rate
            vcfer(jl) = rn_mumpft(jl)*(1 + rn_resphy(jl))*xlim1                             &
                       &     *min(xlim4(jl), xlim5(jl), xlim6(jl), xlim2(jl))
!
! 4.6 micromol photons/J at 550 nm
            perfrm(jl) = rn_alpphy(jl)*stofoo(ji, jj, jk, jl, 3)*4.6_wp*etot(ji, jj, jk)
            docpro = rn_docphy(jl) + (1 - xlimpft(ji, jj, jk, jl))*rn_domphy(jl)
            pctnut = pcmax(jl)*xlimpft(ji, jj, jk, jl)*tgfunc(ji, jj, jk, jl)

! light limitation
            xlim8 = (1 - exp(-perfrm(jl)/(pctnut + rtrn)))
            pcphot(jl) = pctnut*xlim8
            rhochl(jl) = rn_thmphy(jl)*pcphot(jl)/(perfrm(jl) + rtrn)
!
            IF (ln_lop) THEN
               lim8light(ji, jj, jk, jl - jpcru) = xlim8
            END IF
!
! synthesis rates
            prophy(ji, jj, jk, jl, 3) = rhochl(jl)*pcphot(jl)*tr(ji, jj, jk, jl, Kbb)*rfact
            prophy(ji, jj, jk, jl, 2) = vcfer(jl)*xlim8*tgfunc(ji, jj, jk, jl)                   &
                                       &     *tr(ji, jj, jk, jl, Kbb)*rfact/rjjss
            prophy(ji, jj, jk, jl, 1) = pcphot(jl)*tr(ji, jj, jk, jl, Kbb)*rfact
            docphy(ji, jj, jk, jl) = prophy(ji, jj, jk, jl, 1)*docpro
         END DO
!
         IF (ln_lop) THEN
            lim2mmfe(ji, jj, jk, 1) = xlim2(jpdia)
            lim2mmfe(ji, jj, jk, 2) = xlim2(jpmix)
            lim2mmfe(ji, jj, jk, 3) = xlim2(jpcoc)
            lim2mmfe(ji, jj, jk, 4) = xlim2(jppic)
            lim2mmfe(ji, jj, jk, 5) = xlim2(jppha)
            lim2mmfe(ji, jj, jk, 6) = xlim2(jpfix)
         END IF
!
! FE/C and Si/C of diatoms
! -------------------------------------------------------------------
!
!    - Si/C increases with iron stress and silicate availability
!    - Si/C is increased for very high Si concentrations to mimic the very high ratios observed in
!      the Southern Ocean (silpot2)
!    - a maximum value of 0.5 is applied to the Si:C ratio based on the higher bound for high
!      nutrient low chlorophyll regions in Treguer et al., Biogeosciences (2021)
!
! -------------------------------------------------------------------
!
         silpot1 = rn_ferbsi*min(1._wp, tr(ji, jj, jk, jpsil, Kbb)/rn_sildia)*                &
       &   (1 - min(tr(ji, jj, jk, jpfer, Kbb)/rn_kmfphy(jpdia), 1._wp))
         silpot2 = rn_silbsi*tr(ji, jj, jk, jpsil, Kbb)/(tr(ji, jj, jk, jpsil, Kbb) + rn_kmsbsi)
         silfac = max(silpot1, silpot2)
         ysopt = min(rn_bsidia*silfac, 0.5_wp)
         prorca3(ji, jj, jk) = prophy(ji, jj, jk, jpdia, 1)*ysopt*tmask(ji, jj, jk)
      END DO
      END DO
      END DO
      IF (lwp) CALL FLUSH (numout)
!
! Output the limits of phytoplankton variables
! --------------------------------------------
!
      IF (ln_lop) THEN
         if (is_output("lim2mmfe_dia")) call output_variable("lim2mmfe_dia", lim2mmfe(:, :, :, 1))
         if (is_output("lim2mmfe_mix")) call output_variable("lim2mmfe_mix", lim2mmfe(:, :, :, 2))
         if (is_output("lim2mmfe_coc")) call output_variable("lim2mmfe_coc", lim2mmfe(:, :, :, 3))
         if (is_output("lim2mmfe_pic")) call output_variable("lim2mmfe_pic", lim2mmfe(:, :, :, 4))
         if (is_output("lim2mmfe_pha")) call output_variable("lim2mmfe_pha", lim2mmfe(:, :, :, 5))
         if (is_output("lim2mmfe_fix")) call output_variable("lim2mmfe_fix", lim2mmfe(:, :, :, 6))
!
         if (is_output("lim3fe_dia")) call output_variable("lim3fe_dia", lim3fe(:, :, :, 1))
         if (is_output("lim3fe_mix")) call output_variable("lim3fe_mix", lim3fe(:, :, :, 2))
         if (is_output("lim3fe_coc")) call output_variable("lim3fe_coc", lim3fe(:, :, :, 3))
         if (is_output("lim3fe_pic")) call output_variable("lim3fe_pic", lim3fe(:, :, :, 4))
         if (is_output("lim3fe_pha")) call output_variable("lim3fe_pha", lim3fe(:, :, :, 5))
         if (is_output("lim3fe_fix")) call output_variable("lim3fe_fix", lim3fe(:, :, :, 6))
!
         if (is_output("lim4po4_dia")) call output_variable("lim4po4_dia", lim4po4(:, :, :, 1))
         if (is_output("lim4po4_mix")) call output_variable("lim4po4_mix", lim4po4(:, :, :, 2))
         if (is_output("lim4po4_coc")) call output_variable("lim4po4_coc", lim4po4(:, :, :, 3))
         if (is_output("lim4po4_pic")) call output_variable("lim4po4_pic", lim4po4(:, :, :, 4))
         if (is_output("lim4po4_pha")) call output_variable("lim4po4_pha", lim4po4(:, :, :, 5))
         if (is_output("lim4po4_fix")) call output_variable("lim4po4_fix", lim4po4(:, :, :, 6))
!
         if (is_output("lim5si_dia")) call output_variable("lim5si_dia", lim5si(:, :, :, 1))
!
         if (is_output("lim6din_dia")) call output_variable("lim6din_dia", lim6din(:, :, :, 1))
         if (is_output("lim6din_mix")) call output_variable("lim6din_mix", lim6din(:, :, :, 2))
         if (is_output("lim6din_coc")) call output_variable("lim6din_coc", lim6din(:, :, :, 3))
         if (is_output("lim6din_pic")) call output_variable("lim6din_pic", lim6din(:, :, :, 4))
         if (is_output("lim6din_pha")) call output_variable("lim6din_pha", lim6din(:, :, :, 5))
         if (is_output("lim6din_fix")) call output_variable("lim6din_fix", lim6din(:, :, :, 6))
!
         if (is_output("lim8light_dia")) then
            call output_variable("lim8light_dia", lim8light(:, :, :, 1))
         end if
         if (is_output("lim8light_mix")) then
            call output_variable("lim8light_mix", lim8light(:, :, :, 2))
         end if
         if (is_output("lim8light_coc")) then
            call output_variable("lim8light_coc", lim8light(:, :, :, 3))
         end if
         if (is_output("lim8light_pic")) then
            call output_variable("lim8light_pic", lim8light(:, :, :, 4))
         end if
         if (is_output("lim8light_pha")) then
            call output_variable("lim8light_pha", lim8light(:, :, :, 5))
         end if
         if (is_output("lim8light_fix")) then
            call output_variable("lim8light_fix", lim8light(:, :, :, 6))
         end if
      END IF
!
   !!======================================================================
   END SUBROUTINE compute_production
end module bgcpro
