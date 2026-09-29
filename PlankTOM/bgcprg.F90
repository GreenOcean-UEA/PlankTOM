module planktom_prg
  implicit none(type, external)

  private

  public bgcprg

contains
  subroutine bgcprg(kt, Kbb, Kmm, Krhs)
! This module orchestrates calls into chemistry, biology, sediment, and flux components.
! It includes initialisation, calculation of inventories, and per-step execution.

   !!======================================================================
   !!                     ***  ROUTINE bgcprg  ***
   !!
   !! TOP : PlankTOM ecosystem model
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!======================================================================
   !!
   !!   History     :  PISCES        !  2001  (O. Aumont) original code
   !!
   !!                  PlankTOM4     !  2002  (E.T. Buitenhuis) improved zooplankton
   !!                  PlankTOM5     !  2006  (E.T. Buitenhuis, M. Vogt, M. Manizza) 5 PFTs
   !!                  PlankTOM10    !  2016  (E.T. Buitenhuis, C. Le Quere) 10 PFTs
   !!                  PlankTOM11    !  2021  (R. Wright) addition of jellyfish PFT
   !!                  PlankTOM12    !  2024  (E.T. Buitenhuis, R. Wright, J. Guest)
   !!                                          12 PFTs consolidated
   !!                  -             !  2025  (E.T. Buitenhuis, C. Le Quere)
   !!                                          code review and documentation
   !!                  -             !  2026  (P. Townsend, E.T. Buitenhuis, C. Le Quere)
   !!                                          migrated to NEMO 5
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Purpose     :  call bio. sources and sinks routines for the PlankTOM model
   !!
   !!   Action      :  calls subroutines
   !!                  bgcint  :  initialise common variables
   !!                  bgcche  :  set chemical constants
   !!                  bgclys  :  calculates CaCO3 saturation in the water column
   !!                  bgcbio  :  ecosystem model
   !!                  bgcsed  :  compute loss of organic matter in the sediments
   !!                  bgcflx  :  calculate gas exchange
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
   !!                  https://zenodo.org/records/17909807
   !!
   !!----------------------------------------------------------------------
!
! parameters and commons
    !USE trc             !  TOP variables
    use trp_trc, only: tr, ctrcnm    !  passive tracers
    use par_planktom, only: jp_planktom, jphoc, jpufe, jpdoc, jppoc, jpdia,   &
       &   jppft, jpsfe, jpbfe, jpbac, jpzft, jpdfe, jpdic, jppo4, jpfer,     &
       &   jpsil, jpbsi, jpdsi, jpoxy
    use sms_planktom, only: ngochoc, qcumul, volumt, ferat3, rato2c,   &  !  sms trends
       &   sedcor, extinp, rfact, raass
# if defined key_trc_dms
    use sms_planktom, only: dms_snkcount, dmd_snkcount
# endif
    use oce_trc, only: wp, jpi, jpj, jpk, jpkm1, nit000, nitend,   &  !  ocean variables
       &   lwp, numout, ntsi, ntsj, ntei, ntej
    use lib_mpp, only: mpp_sum    !  distributed memory computing library
    use bgcint, only: initialise_planktom
    use bgcche, only: compute_chemical_variables
    use bgclys, only: compute_caco3_variables
    use bgcsed, only: compute_organic_sediment_loss
    use bgcflx, only: calculate_fluxes
    use bgcbio, only: calculate_ecosystem

!
    integer, intent(in) :: kt, Kbb, Kmm, Krhs
!
! local variables
    integer :: ji, jj, jk, jn
    real(wp) :: total(jp_planktom), totaf(jp_planktom)
    real(wp) :: totic, totif, totec, totef, units
!
    real(wp), dimension(jpi, jpj, jpk, jp_planktom) :: ztrb
!
! Initialisation of variables and calculation of inventories
! ----------------------------------------------------------
!
! If no zpft adds to HOC, set HOC to 0 so that the results are the same as the model without HOC
    if ((kt == nit000) .and. (ngochoc <= 1)) then
      tr(:, :, :, jphoc, Kbb) = 0.
      tr(:, :, :, jphoc, Kmm) = 0.
      tr(:, :, :, jphoc, Krhs) = 0.
      !
      tr(:, :, :, jpufe, Kbb) = 0.
      tr(:, :, :, jpufe, Kmm) = 0.
      tr(:, :, :, jpufe, Krhs) = 0.
    end if
!
    if (kt == nit000) then
      qcumul = 0.
    end if
!
    total = 0.
    do jn = 1, jp_planktom
      do jk = 1, jpkm1
        do jj = ntsj, ntej
          do ji = ntsi, ntei
            total(jn) = total(jn) + tr(ji, jj, jk, jn, Kbb)*volumt(ji, jj, jk)
          end do
        end do
      end do
    end do
#  if defined key_mpp_mpi
    call mpp_sum("bgcprg", total)
#  endif
!
    totic = total(jpdoc)
    do jn = jppoc, jpdia + jppft - 1
      totic = totic + total(jn)
    end do
!
    totif = total(jpsfe) + total(jpbfe) + total(jpufe)
    do jn = jpbac, jpbac + jpzft
      totif = totif + total(jn)*ferat3
    end do
!
    do jn = jpdfe, jpdfe + jppft - 1
      totif = totif + total(jn)
    end do
!
    if (kt == nit000) then
      if (lwp) then
        write (numout, *) ""
        write (numout, *) "total inventory by element"
        write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~~~~"
        write (numout, *) "bgcprg start C  ", totic + total(jpdic)
        write (numout, *) "bgcprg start P  ", totic + total(jppo4)
        write (numout, *) "bgcprg start Fe ", totif + total(jpfer)
        write (numout, *) "bgcprg start Si ", total(jpsil) + total(jpbsi) + total(jpdsi)
        write (numout, *) "bgcprg start O2 ", total(jpoxy) - rato2c*totic

        write (numout, *) ""
        write (numout, *) "total inventory by tracer"
        write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~~~"
        write (numout, *) "bgcprg start"
        do jn = 1, jp_planktom
          write (numout, *) "      tracer start ", ctrcnm(jn) (1:10), total(jn)
        end do
        write (numout, *) ""
      end if
    end if
!
    if (lwp) then
      write (numout, *) ""
      write (numout, *) "PlankTOM ecosystem model"
      write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~~"
      write (numout, *) "run PlankTOM subroutines at timestep kt = ", kt
    end if
    if (lwp) call flush (numout)
!
! Store tracer concentrations before running PlankTOM (cf. PISCES)
! ----------------------------------------------------------------
!
!      DO jn = 1, jp_planktom
!        ztrb(:,:,:,jn) = tr(:,:,:,jn,Kbb)
!      END DO
!
! Interpolate chemical variables
! ------------------------------
!
    if (lwp) write (numout, *) "      call initialise_planktom: interpolate chemical variables"
    call initialise_planktom(kt, Kbb)
    if (lwp) call flush (numout)
!
! Compute chemical variables
! --------------------------
!
    if (lwp) write (numout, *) "      call bgcche : compute chemical variables"
    call compute_chemical_variables
    if (lwp) call flush (numout)
!
! Compute CaCO3 saturation
! ------------------------
!
    if (lwp) write (numout, *) "      call bgclys : compute CaCO3 saturation"
    call compute_caco3_variables(Kbb, Krhs)
    if (lwp) call flush (numout)
!
! Compute biology (ecosystem sources and sinks)
! ---------------------------------------------
!
    if (lwp) write (numout, *) "      call bgcbio : compute biology"
    call calculate_ecosystem(kt, Kbb, Kmm, Krhs)
    if (lwp) call flush (numout)
!
! Close budgets
! -------------
!
    if (lwp) write (numout, *) "      call bgcsed : close budgets"
    call compute_organic_sediment_loss(kt, Kbb, Krhs)
    if (lwp) call flush (numout)
!
!
! Compute surface fluxes
! ----------------------
!
    if (lwp) write (numout, *) "      call bgcflx : compute surface fluxes"
    call calculate_fluxes(Kbb, Krhs)
    if (lwp) call flush (numout)
!
! calculate changes in total passive tracer inventories, to detect coding errors
    totaf = 0.
    do jn = 1, jp_planktom
      do jk = 1, jpkm1
        do jj = ntsj, ntej
          do ji = ntsi, ntei
            totaf(jn) = totaf(jn) + tr(ji, jj, jk, jn, Kbb)*volumt(ji, jj, jk)
          end do
        end do
      end do
    end do
!
#  if defined key_mpp_mpi
    call mpp_sum("bgcprg", totaf)
#  endif
!
    do jn = 1, jp_planktom
      qcumul(jn) = qcumul(jn) + totaf(jn) - total(jn)
    end do
!
    if (kt == nitend) then
!
      totec = totaf(jpdoc)
      do jn = jppoc, jpdia + jppft - 1
        totec = totec + totaf(jn)
      end do
!
      totef = totaf(jpsfe) + totaf(jpbfe) + totaf(jpufe)
      do jn = jpbac, jpbac + jpzft
        totef = totef + totaf(jn)*ferat3
      end do
!
      do jn = jpdfe, jpdfe + jppft - 1
        totef = totef + totaf(jn)
      end do
!
      if (lwp) then
        write (numout, *) ""
        write (numout, *) "total inventory by element"
        write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~~~~"
        write (numout, *) "bgcprg end C  ", totec + totaf(jpdic)
        write (numout, *) "bgcprg end P  ", totec + totaf(jppo4)
        write (numout, *) "bgcprg end Fe ", totef + totaf(jpfer)
        write (numout, *) "bgcprg end Si ", totaf(jpsil) + totaf(jpbsi) + totaf(jpdsi)
        write (numout, *) "bgcprg end O2 ", totaf(jpoxy) - rato2c*totec

        write (numout, *) ""
        write (numout, *) "total inventory by tracer"
        write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~~~"
        write (numout, *) "bgcprg end"
        do jn = 1, jp_planktom
          write (numout, *) "      tracer end ", ctrcnm(jn) (1:10), totaf(jn)
        end do
      end if
!
      totec = qcumul(jpdoc)
      do jn = jppoc, jpdia + jppft - 1
        totec = totec + qcumul(jn)
      end do
!
      totef = qcumul(jpsfe) + qcumul(jpbfe) + qcumul(jpufe)
      do jn = jpbac, jpbac + jpzft
        totef = totef + qcumul(jn)*ferat3
      end do
!
      do jn = jpdfe, jpdfe + jppft - 1
        totef = totef + qcumul(jn)
      end do
!
      if (lwp) then
        write (numout, *) ""
        write (numout, *) "total budget by element"
        write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~~"
        write (numout, *) "bgcprg budget C  ", totec + qcumul(jpdic)
        write (numout, *) "bgcprg budget P  ", totec + qcumul(jppo4)
        write (numout, *) "bgcprg budget Fe ", totef + qcumul(jpfer)
        write (numout, *) "bgcprg budget Si ", qcumul(jpsil) + qcumul(jpbsi) + qcumul(jpdsi)
        write (numout, *) "bgcprg budget O2 ", qcumul(jpoxy) - rato2c*totec

        write (numout, *) ""
        write (numout, *) "total budget by tracer"
        write (numout, *) "~~~~~~~~~~~~~~~~~~~~~~"
        write (numout, *) "bgcprg budget"
        do jn = 1, jp_planktom
          write (numout, *) "      tracer budget ", ctrcnm(jn) (1:10), qcumul(jn)
        end do
      end if
      if (lwp) call flush (numout)
    end if
!
! Reset trends to zero and update concentrations (cf. PISCES)
! -----------------------------------------------------------
!
!      DO jn = 1, jp_planktom
!        tr(:,:,:,jn,Krhs) = 0._wp
!      END DO
!
!      DO jn = 1, jp_planktom
!        tr(:,:,:,jn,Krhs) = ( tr(:,:,:,jn,Kbb) - ztrb(:,:,:,jn) ) * rfactr
!        tr(:,:,:,jn,Kbb)  = ztrb(:,:,:,jn)
!      END DO
!
!
   !!======================================================================
  end subroutine bgcprg
end module planktom_prg
