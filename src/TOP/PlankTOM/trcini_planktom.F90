MODULE trcini_planktom
   !!======================================================================
   !!                  ***  MODULE trcini_planktom  ***
   !!
   !! TOP : initialisation of PlankTOM biological and chemical variables
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!----------------------------------------------------------------------
   !!
   !!   'key_planktom'     :      use the PlankTOM ecosystem model
   !!   'key_trc_n2o'      :      calculates N2O fluxes
   !!   'key_trc_ch4'      :      calculates CH4 fluxes
   !!   'key_trc_piic'     :      additional tracer with pre-industrial DIC
   !!
   !!----------------------------------------------------------------------
   !!
   !!   References (bio.)  :
   !!   References (chem.) :
   !!
   !!----------------------------------------------------------------------
   !! trc_ini_planktom     :  PlankTOM model namelist read
   !!----------------------------------------------------------------------

   IMPLICIT NONE(EXTERNAL)
   PRIVATE

   PUBLIC trc_ini_planktom   ! called by trcini.F90 module

#if defined key_planktom

CONTAINS
   SUBROUTINE trc_ini_planktom( Kmm )
      !!---------------------------------------------------------------------
      !!                 ***  ROUTINE trc_ini_planktom  ***
      !!
      !! ** Purpose  :  initialisation of the PlankTOM biogeochemical model
      !!
      !!---------------------------------------------------------------------
      INTEGER, INTENT(in)  ::  Kmm      ! time level indices

   END SUBROUTINE trc_ini_planktom
#endif
   !!======================================================================
END MODULE trcini_planktom
