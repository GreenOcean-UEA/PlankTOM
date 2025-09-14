SUBROUTINE bgcbio( kt, Kbb, Kmm, Krhs )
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
   !!   Purpose     :  computes all ecosystem sources and sinks
   !! 
   !!   Action      :  calls subroutines
   !!                  bgcpro  :  compute the phytoplankton production
   !!                  bgclos  :  calculate loss terms
   !!                  bgcsnk  :  compute vertical flux (sink) of particular matter
   !!                  bgcnul  :  set processes to zero to protect tracers going negative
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

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: kt, Kbb, Kmm, Krhs

#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcbio
