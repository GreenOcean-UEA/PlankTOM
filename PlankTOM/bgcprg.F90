module planktom_prg
    implicit none(type, external)

    private

    public bgcprg

    contains
SUBROUTINE bgcprg(kt, Kbb, Kmm, Krhs)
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
   USE trp_trc, only: tr, ctrcnm    !  passive tracers
   use par_planktom, only: jp_planktom, jphoc, jpufe, jpdoc, jppoc, jpdia,   &
      &   jppft, jpsfe, jpbfe, jpbac, jpzft, jpdfe, jpdic, jppo4, jpfer,     &
      &   jpsil, jpbsi, jpdsi, jpoxy
   USE sms_planktom, only: ngochoc, qcumul, volumt, ferat3, rato2c,   &  !  sms trends
      &   sedcor, extinp, rfact, raass
# if defined key_trc_dms
   USE sms_planktom, only: dms_snkcount, dmd_snkcount
# endif
   USE oce_trc, only: wp, jpi, jpj, jpk, jpkm1, nit000, nitend,   &  !  ocean variables
      &   lwp, numout, ntsi, ntsj, ntei, ntej
   USE lib_mpp, only: mpp_sum    !  distributed memory computing library
   use bgcint, only: initialise_planktom
   use bgcche, only: compute_chemical_variables
   use bgclys, only: compute_caco3_variables
   use bgcsed, only: compute_organic_sediment_loss
   use bgcflx, only: calculate_fluxes
   use bgcbio, only: calculate_ecosystem

!
   INTEGER, INTENT(in) :: kt, Kbb, Kmm, Krhs
!
! local variables
   INTEGER  :: ji, jj, jk, jn
   REAL(wp) :: total(jp_planktom), totaf(jp_planktom)
   REAL(wp) :: totic, totif, totec, totef, units
!
   REAL(wp), DIMENSION(jpi, jpj, jpk, jp_planktom) :: ztrb
!
! Initialisation of variables and calculation of inventories
! ----------------------------------------------------------
!
! If no zpft adds to HOC, set HOC to 0 so that the results are the same as the model without HOC
      IF ((kt == nit000) .and. (ngochoc <= 1)) THEN
        tr(:,:,:,jphoc,Kbb)  = 0.
        tr(:,:,:,jphoc,Kmm)  = 0.
        tr(:,:,:,jphoc,Krhs) = 0.
 !
        tr(:,:,:,jpufe,Kbb)  = 0.
        tr(:,:,:,jpufe,Kmm)  = 0.
        tr(:,:,:,jpufe,Krhs) = 0.
      END IF
!
      IF (kt == nit000) THEN
        qcumul = 0.
      END IF
!
      total = 0.
      DO jn = 1, jp_planktom
        DO jk = 1, jpkm1
        DO jj = ntsj, ntej
        DO ji = ntsi, ntei
          total(jn) = total(jn)+tr(ji,jj,jk,jn,Kbb)*volumt(ji,jj,jk)
        END DO
        END DO
        END DO
      END DO
#  if defined key_mpp_mpi
      CALL mpp_sum("bgcprg", total)
#  endif
!
      totic = total(jpdoc)
      DO jn = jppoc, jpdia+jppft-1
        totic = totic+total(jn)
      END DO
!
      totif = total(jpsfe)+total(jpbfe)+total(jpufe)
      DO jn = jpbac, jpbac+jpzft
        totif = totif+total(jn)*ferat3
      END DO
!
      DO jn = jpdfe, jpdfe+jppft-1
        totif = totif+total(jn)
      END DO
!
      IF (kt == nit000) THEN
        IF (lwp) THEN
          WRITE(numout,*) ""
          WRITE(numout,*) "total inventory by element"
          WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~"
          WRITE(numout,*) "bgcprg start C  ", totic+total(jpdic)
          WRITE(numout,*) "bgcprg start P  ", totic+total(jppo4)
          WRITE(numout,*) "bgcprg start Fe ", totif+total(jpfer)
          WRITE(numout,*) "bgcprg start Si ", total(jpsil)+total(jpbsi)+total(jpdsi)
          WRITE(numout,*) "bgcprg start O2 ", total(jpoxy)-rato2c*totic

          WRITE(numout,*) ""
          WRITE(numout,*) "total inventory by tracer"
          WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~"
          WRITE(numout,*) "bgcprg start"
          DO jn = 1, jp_planktom
            WRITE(numout,*) "      tracer start ", ctrcnm(jn)(1:10), total(jn)
          END DO
          WRITE(numout,*) ""
        END IF
      END IF
!
      IF (lwp) THEN
        WRITE(numout,*) ""
        WRITE(numout,*) "PlankTOM ecosystem model"
        WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~"
        WRITE(numout,*) "run PlankTOM subroutines at timestep kt = ", kt
      END IF
      IF(lwp) CALL FLUSH(numout)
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
      IF(lwp) WRITE(numout,*) "      call initialise_planktom: interpolate chemical variables"
      CALL initialise_planktom(kt, Kbb)
      IF (lwp) CALL FLUSH(numout)
!
! Compute chemical variables
! --------------------------
!
      IF(lwp) WRITE(numout,*) "      call bgcche : compute chemical variables"
      CALL compute_chemical_variables
      IF (lwp) CALL FLUSH(numout)
!
! Compute CaCO3 saturation
! ------------------------
!
      IF(lwp) WRITE(numout,*) "      call bgclys : compute CaCO3 saturation"
      CALL compute_caco3_variables(Kbb, Krhs)
      IF (lwp) CALL FLUSH(numout)
!
! Compute biology (ecosystem sources and sinks)
! ---------------------------------------------
!
      IF(lwp) WRITE(numout,*) "      call bgcbio : compute biology"
      CALL calculate_ecosystem(kt, Kbb, Kmm, Krhs)
      IF (lwp) CALL FLUSH(numout)
!
! Close budgets
! -------------
!
      IF(lwp) WRITE(numout,*) "      call bgcsed : close budgets"
      CALL compute_organic_sediment_loss(kt, Kbb, Krhs)
      IF (lwp) CALL FLUSH(numout)
!
      IF (kt == nitend) THEN
# if defined key_mpp_mpi
        CALL mpp_sum("bgcprg", sedcor)
# endif
!
! print the applied correction
        units = rfact/raass*100
        IF(lwp) THEN
          WRITE(numout,31) "bottom water cor. lacked [mol]", sedcor
          WRITE(numout,31) " which is % of external inputs", (sedcor(ji)/extinp(ji)*units, ji=1,7)
          WRITE(numout,*)  ""
          31 FORMAT(a43, 7f20.5)
        END IF
# if defined key_trc_dms
        IF(lwp) THEN
          WRITE(numout,*) "            dms sinks converted to sources ", dms_snkcount, " times"
          WRITE(numout,*) "            dmd sinks converted to sources ", dmd_snkcount, " times"
          WRITE(numout,*) ""
        END IF
# endif
      END IF
!
! Compute surface fluxes
! ----------------------
!
      IF(lwp) WRITE(numout,*) "      call bgcflx : compute surface fluxes"
      CALL calculate_fluxes(Kbb, Krhs)
      IF (lwp) CALL FLUSH(numout)
!
! calculate changes in total passive tracer inventories, to detect coding errors
      totaf = 0.
      DO jn = 1, jp_planktom
        DO jk = 1, jpkm1
        DO jj = ntsj, ntej
        DO ji = ntsi, ntei
          totaf(jn) = totaf(jn)+tr(ji,jj,jk,jn,Kbb)*volumt(ji,jj,jk)
        END DO
        END DO
        END DO
      END DO
!
#  if defined key_mpp_mpi
      CALL mpp_sum("bgcprg",totaf)
#  endif
!
      DO jn = 1, jp_planktom
        qcumul(jn) = qcumul(jn)+totaf(jn)-total(jn)
      END DO
!
      IF (kt == nitend) THEN
!
        totec = totaf(jpdoc)
        DO jn = jppoc, jpdia+jppft-1
          totec = totec+totaf(jn)
        END DO
!
        totef = totaf(jpsfe)+totaf(jpbfe)+totaf(jpufe)
        DO jn = jpbac, jpbac+jpzft
          totef = totef+totaf(jn)*ferat3
        END DO
!
        DO jn = jpdfe, jpdfe+jppft-1
          totef = totef+totaf(jn)
        END DO
!
        IF (lwp) THEN
          WRITE(numout,*) ""
          WRITE(numout,*) "total inventory by element"
          WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~~"
          WRITE(numout,*) "bgcprg end C  ", totec+totaf(jpdic)
          WRITE(numout,*) "bgcprg end P  ", totec+totaf(jppo4)
          WRITE(numout,*) "bgcprg end Fe ", totef+totaf(jpfer)
          WRITE(numout,*) "bgcprg end Si ", totaf(jpsil)+totaf(jpbsi)+totaf(jpdsi)
          WRITE(numout,*) "bgcprg end O2 ", totaf(jpoxy)-rato2c*totec

          WRITE(numout,*) ""
          WRITE(numout,*) "total inventory by tracer"
          WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~~~"
          WRITE(numout,*) "bgcprg end"
          DO jn = 1, jp_planktom
            WRITE(numout,*) "      tracer end ", ctrcnm(jn)(1:10), totaf(jn)
          END DO
        END IF
!
        totec = qcumul(jpdoc)
        DO jn = jppoc, jpdia+jppft-1
          totec = totec+qcumul(jn)
        END DO
!
        totef = qcumul(jpsfe)+qcumul(jpbfe)+qcumul(jpufe)
        DO jn = jpbac, jpbac+jpzft
          totef = totef+qcumul(jn)*ferat3
        END DO
!
        DO jn = jpdfe, jpdfe+jppft-1
          totef = totef+qcumul(jn)
        END DO
!
        IF (lwp) THEN
          WRITE(numout,*) ""
          WRITE(numout,*) "total budget by element"
          WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~~"
          WRITE(numout,*) "bgcprg budget C  ", totec+qcumul(jpdic)
          WRITE(numout,*) "bgcprg budget P  ", totec+qcumul(jppo4)
          WRITE(numout,*) "bgcprg budget Fe ", totef+qcumul(jpfer)
          WRITE(numout,*) "bgcprg budget Si ", qcumul(jpsil)+qcumul(jpbsi)+qcumul(jpdsi)
          WRITE(numout,*) "bgcprg budget O2 ", qcumul(jpoxy)-rato2c*totec

          WRITE(numout,*) ""
          WRITE(numout,*) "total budget by tracer"
          WRITE(numout,*) "~~~~~~~~~~~~~~~~~~~~~~"
          WRITE(numout,*) "bgcprg budget"
          DO jn = 1, jp_planktom
            WRITE(numout,*) "      tracer budget ", ctrcnm(jn)(1:10), qcumul(jn)
          END DO
        END IF
        IF (lwp) CALL FLUSH(numout)
      END IF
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
END SUBROUTINE bgcprg
end module planktom_prg
