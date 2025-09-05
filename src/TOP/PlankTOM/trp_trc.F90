MODULE trp_trc
   !!======================================================================
   !!                        ***  trp_trc  ***
   !!
   !! TOP :
   !!
   !!======================================================================
   !!
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!
   !!----------------------------------------------------------------------
!
!#if defined key_planktom
   ! passive tracers fields
   USE trc , ONLY : &
      tr      =>  tr      !  tracer field (after)

   ! non-centered advection scheme (smolarkiewicz)
   USE trc , ONLY : &
      rtrn    =>  rtrn    !  value for truncation (NAMELIST)

   USE trc , ONLY : &
      ctrcnm  =>  ctrcnm  !  value for truncation (NAMELIST)

   IMPLICIT NONE(EXTERNAL)
   PUBLIC
!
!#endif
   !!======================================================================
END MODULE trp_trc
