SUBROUTINE bgcflx
   !!======================================================================
   !!                       ***  ROUTINE bgcflx  ***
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
   !!   Purpose     :  calculates the gas exchange and chemistry at sea surface
   !!
   !!   Method      :  solving system of two non-lieanr simultaneous eqautions for
   !!                  [H2CO2]i and [H+]
   !! 
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE trc
   USE trp_trc
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables
   USE iom

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: ji, jj

#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcflx
