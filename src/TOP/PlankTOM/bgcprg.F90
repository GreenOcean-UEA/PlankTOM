SUBROUTINE bgcprg( kt, Kbb, Kmm, Krhs )
   !!======================================================================
   !!                     ***  ROUTINE bgcprg  ***
   !!
   !! TOP : call bio. sources and sinks routines for the PlankTOM model
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!----------------------------------------------------------------------
   !!
   !!   Action : calls subroutines
   !!            bgcche    :      blah blah blah
   !!            bgcint    :
   !!            bgclys    :
   !!            bgcbio    :
   !!            bgcsed    :
   !!            bgcflx    :
   !!
   !!   References         :      PlankTOM12 manual, Buitenhuis et al. 2023
   !!                             https://zenodo.org/records/8388158
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE sms_planktom    ! sms trends
   USE oce_trc         ! Ocean variables
   USE iom             ! I/O manager

   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: kt, Kbb, Kmm, Krhs

#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgcprg
