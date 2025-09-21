SUBROUTINE bgclos
   !!======================================================================
   !!                       ***  ROUTINE bgclos  ***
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
   !!   Purpose     :  calculate loss terms of all plankton
   !!
   !!   References  :  PlankTOM12 manual, Buitenhuis et al. (2023)
   !!                  https://zenodo.org/records/8388158
   !!
   !!                  Vogt et al., (2010) doi:10.1029/2009JC00552
   !!
   !!                  Buitenhuis et al., (2019) doi:10.1029/2018GB006110
   !!
   !!                  Wright et al., (2021) doi:10.5194/bg-18-1291-2021
   !!
   !!                  Le Quéré et al., Biogeosciences (2016)
   !!
   !!----------------------------------------------------------------------
#if defined key_planktom && key_top
!
! parameters and commons
   USE trp_trc
   USE sms_planktom               ! sms trends
   USE oce_trc                    ! ocean variables
!
   IMPLICIT NONE(EXTERNAL)
!
! local variables
   INTEGER :: ji, jj, jk, jl, jm, jn
!
#endif
!
   RETURN
   !!======================================================================
END SUBROUTINE bgclos
