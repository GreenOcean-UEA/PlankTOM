module output

   implicit none(type, external)
   private

   public planktom_output

contains
   subroutine planktom_output(kt, Kmm)

      use par_planktom, only: jp_planktom
      use trc, only: tr, ctrcnm
      use iom, only: iom_use, iom_put

      integer, intent(in)  :: kt   !  time step
      integer, intent(in)  :: Kmm  !  time level indices

      integer :: jn

      ! write the tracer concentrations in the file
      do jn = 1, jp_planktom
        if(iom_use(ctrcnm(jn))) then
          call iom_put(ctrcnm(jn), tr(:,:,:,jn,Kmm))
        end if
      end do
   end subroutine planktom_output
#endif
   !!======================================================================
end module output
