SUBROUTINE bgclys
   !!======================================================================
   !!                       ***  ROUTINE bgclys  ***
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
   !!   Purpose     :  calculate degree of calcite saturation in the water column
   !!                  dissolution/precipiation of CaCO2 and loss of CaCO3 to the CaCO3 sediment
   !!                  pool
   !! 
   !!   Method      :  [H+] and [CO3--] for the actual time step are calculated by Newton-Raphson
   !!                  iteration (e.g. Scarborough, 1958)
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!                  Scarborough, J. (1958) Numerical Mathematial Analysis.
   !!                  Oxford University Press, London, 4th Ed., 576 pp..
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE trp_trc
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: ji, jj, jk, jn

#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgclys
