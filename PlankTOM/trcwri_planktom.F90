MODULE trcwri_planktom
   !!======================================================================
   !!                   ***  MODULE trcwri_planktom  ***
   !!
   !! TOP : PlankTOM ecosystem model
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!---------------------------------------------------------------------
   !!
   !!   Purpose  :  output PlankTOM tracer concentrations to file
   !!
   !!---------------------------------------------------------------------
   !!   trc_wri_planktom  :  output tracer concentrations
   !!----------------------------------------------------------------------
   USE trc                !  passive tracers common variables
   USE sms_planktom       !  PlankTOM variables
   USE iom                !  I/O manager

   implicit none(type, external)
   PRIVATE

   PUBLIC trc_wri_planktom  !  called by trcwri.F90 module

#if defined key_top && defined key_xios
!
! Substitutions
# include "do_loop_substitute.h90"
# include "domzgr_substitute.h90"
!
CONTAINS
   SUBROUTINE trc_wri_planktom( kt, Kmm )
      !!---------------------------------------------------------------------
      !!                  ***  ROUTINE trc_wri_planktom  ***
      !!
      !! ** Purpose  :  output passive tracers fields
      !!
      !!---------------------------------------------------------------------
      !
      INTEGER, INTENT(in)  :: kt   !  time step
      INTEGER, INTENT(in)  :: Kmm  !  time level indices
      !
      INTEGER              :: jn
      !
      ! write the tracer concentrations in the file
      ! -------------------------------------------
      DO jn = 1, jp_planktom
        IF( iom_use( ctrcnm(jn) ) ) THEN
          CALL iom_put( ctrcnm(jn), tr(:,:,:,jn,Kmm) )
        END IF
      END DO
      !
   END SUBROUTINE trc_wri_planktom
#endif
   !!======================================================================
END MODULE trcwri_planktom
