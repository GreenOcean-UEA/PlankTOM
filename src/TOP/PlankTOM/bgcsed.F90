SUBROUTINE bgcsed( kt )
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
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE trp_trc
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables
   USE lib_mpp
   USE lbclnk
   USE dom_oce, ONLY : mbkt => mbkt  !  number of ocean levels (= 0, 1, ..., jpk-1)

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: kt

#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcsed
