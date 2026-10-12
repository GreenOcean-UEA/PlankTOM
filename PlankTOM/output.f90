module output

  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64
  use iom, only: iom_use, iom_put

  implicit none(type, external)
  private

  public output_variable

  public is_output

   public planktom_output

  interface output_variable
    module procedure output_var_2d_sp, output_var_2d_dp, output_var_3d_sp, output_var_3d_dp
  end interface output_variable

  contains

  function is_output(var_name) result(answer)
    character(len=*), intent(in) :: var_name
    logical :: answer

    ! Check enm_use here too
    answer = iom_use(var_name)
  end function is_output

  subroutine output_var_2d_sp(var_name, var)

    character(len=*), intent(in) :: var_name
    real(sp), intent(in) :: var(:,:)

    call iom_put(var_name, var)

    ! ENM/Eophis output will go here, e.g.
    ! if(enm_use(var_name)) then
    !   eophis_put(var_name, var)
    ! end if

  end subroutine output_var_2d_sp

  subroutine output_var_2d_dp(var_name, var)

    character(len=*), intent(in) :: var_name
    real(dp), intent(in) :: var(:,:)

    call iom_put(var_name, var)

  end subroutine output_var_2d_dp

  subroutine output_var_3d_sp(var_name, var)

    character(len=*), intent(in) :: var_name
    real(sp), intent(in) :: var(:,:,:)

    call iom_put(var_name, var)

  end subroutine output_var_3d_sp

  subroutine output_var_3d_dp(var_name, var)

    character(len=*), intent(in) :: var_name
    real(dp), intent(in) :: var(:,:,:)

    call iom_put(var_name, var)

  end subroutine output_var_3d_dp

   subroutine planktom_output(kt, Kmm)

      use par_planktom, only: jp_planktom
      use trc, only: tr, ctrcnm
      use iom, only: iom_use, iom_put

      integer, intent(in)  :: kt   !  time step
      integer, intent(in)  :: Kmm  !  time level indices

      integer :: jn

      ! write the tracer concentrations in the file
      do jn = 1, jp_planktom
        if(is_output(ctrcnm(jn))) then
          call output_variable(ctrcnm(jn), tr(:,:,:,jn,Kmm))
        end if
      end do
   end subroutine planktom_output

end module output
