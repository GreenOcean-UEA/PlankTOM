module trcwri_my_trc
   !!======================================================================
   !!                       *** MODULE trcwri ***
   !!     trc_wri_my_trc   :  outputs of concentration fields
   !!======================================================================
   !!----------------------------------------------------------------------
   !! History :      !  2007  (C. Ethe, G. Madec)  Original code
   !!                !  2016  (C. Ethe, T. Lovato) Revised architecture
   !!----------------------------------------------------------------------

   implicit none(type, external)
   private

   public trc_wri_my_trc

   !!----------------------------------------------------------------------
   !! NEMO/TOP 5.0, NEMO Consortium (2024)
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!----------------------------------------------------------------------
  contains

#if defined key_top && defined key_xios

   subroutine trc_wri_my_trc(kt, Kmm)
      !!---------------------------------------------------------------------
      !!                     ***  ROUTINE trc_wri_trc  ***
      !!
      !! ** Purpose :   output passive tracers fields
      !!---------------------------------------------------------------------

      use output, only: planktom_output

      integer, intent(in)  :: kt    ! time step
      integer, intent(in)  :: Kmm   ! time level indices
      !
      call planktom_output(kt, Kmm)
      !
   end subroutine trc_wri_my_trc

#else

   subroutine trc_wri_my_trc(Kmm)
      integer, intent(in) ::   Kmm   ! time-level index
      !
   end subroutine trc_wri_my_trc

#endif

end module trcwri_my_trc
