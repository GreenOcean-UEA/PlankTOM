SUBROUTINE bgcint( kt, Krhs )
   !!======================================================================
   !!                       ***  ROUTINE bgcint  ***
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
   !!   Purpose     :  initialise common variables at the start of PlankTOM
   !! 
   !!   Action      :  - interpolate monthly dust fields
   !!                  - calculate the temperature dependence of growth/grazing
   !!                  - assign susceptibility to advection for crustaceans (unused)
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!                  Wiedenmann et al., Limnology and Oceanography (2009)
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: kt, Krhs

#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcint
