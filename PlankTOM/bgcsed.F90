module bgcsed

  use par_kind, only: wp

  implicit none(type, external)

  private

  public :: compute_organic_sediment_loss

  integer, parameter, private :: silica = 1
  integer, parameter, private :: goc = 2
  integer, parameter, private :: poc = 7
  integer, parameter, private :: bfe = 3
  integer, parameter, private :: sfe = 8
  integer, parameter, private :: doc = 4
  integer, parameter, private :: cal = 5
  integer, parameter, private :: ara = 10
  integer, parameter, private :: gon = 11
  integer, parameter, private :: dic = 12

  contains
  subroutine compute_organic_sediment_loss(kt, Kbb, Krhs)

    ! begin-doc
    !!======================================================================
    !!                       ***  ROUTINE bgcsed  ***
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
    !!   Purpose     :  compute loss of organic matter in the sediments, necessary to balance input
    !!                  of elements from rivers and dust (this is by no way a sediment model,
    !!                  sediment BGC is computed at the end of the subroutine bgcsnk.F90)
    !!
    !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2025)
    !!                  https://zenodo.org/records/17909807
    !!
    !!----------------------------------------------------------------------
    ! end-doc

    ! parameters and commons
    USE trp_trc, only: tr         !  passive tracers
    USE sms_planktom, only: extinp, sedcor, trnsed, rfactr, ratn2c
    use par_oce, only: ntsi, ntei, ntsj, ntej
    USE lib_mpp, only: lk_mpp, mpp_sum         !  distributed memory computing library
    use par_planktom, only: jpdsi, jpgon, jpgoc, jppoc, jphoc, jpbfe, jpufe, jpsfe, jpdoc, jpcal, &
    & jpara, jpdic

    USE dom_oce, ONLY : mbkt => mbkt  !  number of ocean levels (= 0, 1, ..., jpk-1)
    use dom_oce, only: e1t, e2t, e3t_1d, e3t_3d, tmask
    use in_out_manager, only: lwp, numout, nit000, nitend

    ! local variables
    INTEGER, intent(in)  :: kt, Kbb, Krhs
    INTEGER  :: ikt, ji, jj, jn
    integer, parameter :: num_sed_types = 5
    integer, parameter :: num_sed_vars = 12
    integer, parameter :: num_concentrations = 2*num_sed_types
    REAL(wp) :: dummyv(num_sed_types), sumsed(num_sed_vars), botcor(num_concentrations)
    real(wp) :: litres, ztemp, units

#  include "domzgr_substitute.h90"

    !! ------------------------------------------------------------
    !! Loss of biogenic silicon and organic carbon in the sediments
    !! ------------------------------------------------------------
    !!
    ! First, the total inventory is computed
    ! --------------------------------------
    !
    sumsed=0

    DO jj = ntsj, ntej
      DO ji = ntsi, ntei
        ikt = max(mbkt(ji,jj)-1,1)
        litres = 1000*e1t(ji,jj)*e2t(ji,jj)*e3t_0(ji,jj,ikt)*tmask(ji,jj,ikt)
        !
        !       Si budget
        sumsed(silica) = sumsed(silica)+trnsed(ji,jj,jpdsi)*litres
        !
        !       P budget
        sumsed(goc) = sumsed(goc)+trnsed(ji,jj,jpgoc)*litres
        sumsed(poc) = sumsed(poc)+(trnsed(ji,jj,jppoc)+trnsed(ji,jj,jphoc))*litres
        !
        !       Fe budget
        sumsed(bfe) = sumsed(bfe)+(trnsed(ji,jj,jpbfe)+trnsed(ji,jj,jpufe))*litres
        sumsed(sfe) = sumsed(sfe)+trnsed(ji,jj,jpsfe)*litres
        !
        !       DOC budget
        sumsed(doc) = sumsed(doc)+tr(ji,jj,ikt,jpdoc,Kbb)*litres
        !
        !       CaCO3 budget
        sumsed(cal)  = sumsed(cal)+trnsed(ji,jj,jpcal)*litres
        sumsed(ara) = sumsed(ara)+trnsed(ji,jj,jpara)*litres
        !
        !       N budget
        sumsed(gon) = sumsed(gon)+trnsed(ji,jj,jpgon)*litres
        !
        !       C budget
        sumsed(dic) = sumsed(dic)+tr(ji,jj,ikt,jpdic,Kbb)*litres
      end do
    end do
    !
    IF(lk_mpp) CALL mpp_sum("bgcsed", sumsed)
    !
    ! Then the surface inputs of each element are scaled against the sediment inventories, and the
    ! bottom concentrations are multiplied by this scaling factor. Thus, the amount lost in the
    ! sediments equals the supply at the surface (dust+rivers)
    ! --------------------------------------------------------------------------------------------
    !
    ! loop over dSi, totalPOC, totalPOFe, DOC, totalCaCO3
    DO jn = 1, num_sed_types
      !
      dummyv(jn) = sumsed(jn)+sumsed(jn+5)
      !
      ! if the quantity it wants to remove to balance surface inputs (extinp) is less than or equal what is
      ! present in the sediment (dummyv) ...
      IF (extinp(jn) <= dummyv(jn)) THEN
        !
        ! ... then remove extinp from the sediment ...
        botcor(jn)  = 1-extinp(jn)/dummyv(jn)
      ELSE
        !
        ! ... else remove everything there is in the sediment ...
        botcor(jn)  = 0
        !
        ! ... and keep track of how much it was unable to remove
        sedcor(jn)  = sedcor(jn)+extinp(jn)-dummyv(jn)
      END IF
    END DO

    ! if the removal of P (variable 2) is less than what you need to remove for N, then remove
    ! additional N
    ztemp = extinp(6)-sumsed(7)*(1-botcor(2))*ratn2c
    IF (ztemp <= sumsed(11)) THEN
      botcor(6)  = 1-max(ztemp,0._wp)/sumsed(11)
      sedcor(6)  = sedcor(6)+min(ztemp,0._wp)
    ELSE
      botcor(6)  = 0
      sedcor(6)  = sedcor(6)+ztemp-sumsed(11)
    END IF
    !
    ! if the removal of P (variable 2) is less than what you need to remove for C, then remove
    ! additional C
    IF (extinp(7) <= sumsed(12)) THEN
      botcor(7)  = 1-extinp(7)/sumsed(12)
    ELSE
      botcor(7)  = 0
      sedcor(7)  = sedcor(7)+extinp(7)-sumsed(12)
    END IF
    !
    ! only output the sediment inventory at the beginning and end of the run
    IF (kt == nit000 .OR. kt == nitend) THEN
      IF (lwp) THEN
        WRITE(numout,31) "", " Si", "  P", " Fe", "DOC", "Alk", "  N", "  C"
        WRITE(numout,32) "     sediment inventory [Tmol]", (dummyv(jn)*1.e-12_wp, jn=1,5),   &
        &     sumsed(11)*1.e-12_wp, sumsed(12)*1.e-12_wp
        31 FORMAT(a43, 7a20)
        32 FORMAT(a43, 7f20.5)
      END IF
    END IF
    !
    ! Remove material from the sediment
    ! ---------------------------------
    !
    do jj = ntsj, ntej
      do ji = ntsi, ntei
        ikt = max(mbkt(ji,jj)-1, 1)

        trnsed(ji,jj,jpdsi)  = trnsed(ji,jj,jpdsi)*botcor(1)
        trnsed(ji,jj,jpgoc)  = trnsed(ji,jj,jpgoc)*botcor(2)
        trnsed(ji,jj,jphoc)  = trnsed(ji,jj,jphoc)*botcor(2)
        trnsed(ji,jj,jppoc)  = trnsed(ji,jj,jppoc)*botcor(2)
        trnsed(ji,jj,jpbfe)  = trnsed(ji,jj,jpbfe)*botcor(3)
        trnsed(ji,jj,jpufe)  = trnsed(ji,jj,jpufe)*botcor(3)
        trnsed(ji,jj,jpsfe)  = trnsed(ji,jj,jpsfe)*botcor(3)

        tr(ji,jj,ikt,jpdoc,Krhs) = tr(ji,jj,ikt,jpdoc,Krhs)*botcor(4)*rfactr

        trnsed(ji,jj,jpcal)  = trnsed(ji,jj,jpcal)*botcor(5)
        trnsed(ji,jj,jpara)  = trnsed(ji,jj,jpara)*botcor(5)
        trnsed(ji,jj,jpgon)  = trnsed(ji,jj,jpgon)*botcor(6)

        tr(ji,jj,ikt,jpdic,Krhs) = tr(ji,jj,ikt,jpdic,Krhs)*botcor(7)*rfactr
      end do
    end do

    if (kt == nitend) then
# if defined key_mpp_mpi
        call mpp_sum("bgcprg", sedcor)
# endif

! print the applied correction
        units = rfact/raass*100._wp
        if(lwp) then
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

  end subroutine compute_organic_sediment_loss
end module bgcsed
