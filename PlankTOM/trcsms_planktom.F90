MODULE trcsms_planktom
   !!======================================================================
   !!                   ***  MODULE trcsms_planktom  ***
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
   !!   Purpose  :  PlankTOM Source Minus Sink manager
   !!
   !!----------------------------------------------------------------------
   !!   trc_sms_planktom  :  Time loop of passive tracers sms
   !!----------------------------------------------------------------------
   USE sms_planktom

   PUBLIC trc_sms_planktom  !  called by trcsms.F90 module

CONTAINS
   SUBROUTINE trc_sms_planktom( kt, Kbb, Kmm, Krhs )
      !!---------------------------------------------------------------------
      !!                  ***  ROUTINE trc_sms_planktom  ***
      !!
      !! ** Purpose  :  manage calls to biological sources and sinks routines
      !!                in the PlankTOM ecosystem model
      !!
      !!---------------------------------------------------------------------
      !
      USE trp_trc
      use planktom_prg, only: bgcprg
      implicit none(type, external)

      INTEGER, INTENT( in ) ::   kt               ! ocean time-step index
      INTEGER, INTENT( in ) ::   Kbb, Kmm, Krhs   ! time level index
      !
      !!---------------------------------------------------------------------
!
      CALL bgcprg( kt, Kbb, Kmm, Krhs )
!
   END SUBROUTINE trc_sms_planktom
   !!======================================================================
END MODULE trcsms_planktom
