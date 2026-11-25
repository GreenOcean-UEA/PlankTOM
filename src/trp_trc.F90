MODULE trp_trc
   !!======================================================================
   !!                        ***  trp_trc  ***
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
   !!   Purpose     :  ...
   !!
   !!----------------------------------------------------------------------
!
! passive tracers fields
   USE trc , ONLY : &
      tr      =>  tr      !  tracer field
!
! non-centered advection scheme (smolarkiewicz)
   USE trc , ONLY : &
      rtrn    =>  rtrn    !  value for truncation (NAMELIST)

   USE trc , ONLY : &
      ctrcnm  =>  ctrcnm  !  value for truncation (NAMELIST)

   implicit none(type, external)
   private

   ! re-exported from trc
   public :: tr, rtrn, ctrcnm
!
   !!======================================================================
END MODULE trp_trc
